//! Runtime FFTW3 binding for the native backend.
//!
//! We bind the **same** double-precision FFTW3 C library that Julia's `FFTW.jl`
//! uses (path passed in from `FFTW.FFTW_jll.libfftw3`), so the native transforms
//! are bit-parity with the Julia oracle — see `docs/dev/native-port/ARCHITECTURE.md`
//! §4.1 and `MATH.md` §4. The library is located + `dlopen`ed at runtime exactly
//! like `io.rs` does for libhdf5 (no link-time dependency).
//!
//! Phase 0b scope: load the library, build forward/inverse plans (c2c for
//! EnvGrid `fft`/`ifft`; r2c/c2r for RealGrid `rfft`/`irfft`), and prove an
//! FFT→IFFT round-trip. Normalization is applied **explicitly** by the caller
//! (FFTW is unnormalized), matching Julia's `copy_scale!` convention — never
//! folded into the plan.
//!
//! ## Parity note for later phases (do not lose)
//! The planner *flag* (`FFTW_ESTIMATE` vs `FFTW_MEASURE`/`FFTW_PATIENT`) selects
//! the algorithm and therefore the summation order. To get bit-parity at
//! integration (Phase 1+), the flag here must match the one `FFTW.jl` used for
//! the run under test — Luna's package default is `:patient`, but its **test**
//! suite uses `:estimate` (see `test/runtests.jl`). The flag is a parameter for exactly
//! this reason. `FFTW_UNALIGNED` is always set so the new-array execute variants
//! are safe on arbitrary Rust `Vec` buffers.

use libc::{c_int, c_uint, c_void};
use num_complex::Complex;
#[cfg(unix)]
use std::ffi::CStr;
use std::ffi::CString;
use std::path::Path;
use std::sync::{Mutex, OnceLock};

/// FFTW plan **creation** is not thread-safe (only `fftw_execute*` is); concurrent
/// `fftw_plan_*` calls race and crash. We serialize all planning behind this lock,
/// exactly as `FFTW.jl` holds a global planner lock. Execution is unguarded.
static PLANNER_LOCK: Mutex<()> = Mutex::new(());

// ── FFTW constants ──────────────────────────────────────────────────────────
pub const FFTW_FORWARD: c_int = -1;
pub const FFTW_BACKWARD: c_int = 1;
pub const FFTW_MEASURE: c_uint = 0;
pub const FFTW_DESTROY_INPUT: c_uint = 1 << 0;
pub const FFTW_UNALIGNED: c_uint = 1 << 1;
pub const FFTW_PRESERVE_INPUT: c_uint = 1 << 4;
pub const FFTW_PATIENT: c_uint = 1 << 5;
pub const FFTW_ESTIMATE: c_uint = 1 << 6;

/// Opaque FFTW plan pointer.
type FftwPlan = *mut c_void;
/// FFTW's `fftw_complex` is two contiguous f64 — identical layout to
/// `num_complex::Complex<f64>` and Julia `ComplexF64`.
type FftwComplex = [f64; 2];

/// `fftw_iodim` — one dimension's `{n, input_stride, output_stride}` for the
/// guru split-array planning interface (docs/dev/BACKLOG.md S1 item 6, Phase 0). Only
/// rank-1, howmany_rank-0 transforms are used here (single-array 1-D
/// transforms of contiguous re/im buffers) — `is`/`os` are both 1 in every
/// caller below.
#[repr(C)]
#[derive(Clone, Copy)]
struct FftwIoDim {
    n: c_int,
    is_: c_int,
    os: c_int,
}

// ── minimal runtime loader (mirrors io.rs::Library) ─────────────────────────
struct Library {
    handle: *mut c_void,
}

impl Library {
    unsafe fn load(path: &Path) -> Result<Self, String> {
        #[cfg(unix)]
        {
            let path_str = path.to_string_lossy();
            let c_path = CString::new(path_str.as_ref()).map_err(|e| e.to_string())?;
            let handle =
                unsafe { libc::dlopen(c_path.as_ptr(), libc::RTLD_NOW | libc::RTLD_GLOBAL) };
            if handle.is_null() {
                let err = unsafe { libc::dlerror() };
                let msg = if err.is_null() {
                    "Unknown dlopen error".to_string()
                } else {
                    unsafe { CStr::from_ptr(err).to_string_lossy().into_owned() }
                };
                return Err(msg);
            }
            Ok(Self { handle })
        }
        #[cfg(windows)]
        {
            use std::os::windows::ffi::OsStrExt;
            let mut wide: Vec<u16> = path.as_os_str().encode_wide().collect();
            wide.push(0);
            unsafe extern "system" {
                fn LoadLibraryW(lpLibFileName: *const u16) -> *mut c_void;
                fn GetLastError() -> u32;
            }
            let handle = unsafe { LoadLibraryW(wide.as_ptr()) };
            if handle.is_null() {
                return Err(format!("Windows error code: {}", unsafe { GetLastError() }));
            }
            Ok(Self { handle })
        }
    }

    unsafe fn sym(&self, name: &str) -> Option<*mut c_void> {
        let c_name = CString::new(name).ok()?;
        #[cfg(unix)]
        {
            let p = unsafe { libc::dlsym(self.handle, c_name.as_ptr()) };
            if p.is_null() { None } else { Some(p) }
        }
        #[cfg(windows)]
        {
            unsafe extern "system" {
                fn GetProcAddress(h: *mut c_void, name: *const libc::c_char) -> *mut c_void;
            }
            let p = unsafe { GetProcAddress(self.handle, c_name.as_ptr()) };
            if p.is_null() { None } else { Some(p) }
        }
    }
}

impl Drop for Library {
    fn drop(&mut self) {
        unsafe {
            #[cfg(unix)]
            {
                libc::dlclose(self.handle);
            }
            #[cfg(windows)]
            {
                unsafe extern "system" {
                    fn FreeLibrary(h: *mut c_void) -> c_int;
                }
                FreeLibrary(self.handle);
            }
        }
    }
}

/// Candidate library names to try when no explicit path is given.
fn default_names() -> &'static [&'static str] {
    #[cfg(target_os = "macos")]
    {
        &["libfftw3.dylib", "libfftw3.3.dylib"]
    }
    #[cfg(target_os = "windows")]
    {
        &["libfftw3-3.dll", "fftw3.dll"]
    }
    #[cfg(all(unix, not(target_os = "macos")))]
    {
        &["libfftw3.so.3", "libfftw3.so"]
    }
}

// ── bound entry points ──────────────────────────────────────────────────────
type PlanDft1d =
    unsafe extern "C" fn(c_int, *mut FftwComplex, *mut FftwComplex, c_int, c_uint) -> FftwPlan;
type PlanR2c1d = unsafe extern "C" fn(c_int, *mut f64, *mut FftwComplex, c_uint) -> FftwPlan;
type PlanC2r1d = unsafe extern "C" fn(c_int, *mut FftwComplex, *mut f64, c_uint) -> FftwPlan;
type PlanR2c3d =
    unsafe extern "C" fn(c_int, c_int, c_int, *mut f64, *mut FftwComplex, c_uint) -> FftwPlan;
type PlanC2r3d =
    unsafe extern "C" fn(c_int, c_int, c_int, *mut FftwComplex, *mut f64, c_uint) -> FftwPlan;
type PlanDft3d = unsafe extern "C" fn(
    c_int,
    c_int,
    c_int,
    *mut FftwComplex,
    *mut FftwComplex,
    c_int,
    c_uint,
) -> FftwPlan;
type ExecDft = unsafe extern "C" fn(FftwPlan, *mut FftwComplex, *mut FftwComplex);
type ExecR2c = unsafe extern "C" fn(FftwPlan, *mut f64, *mut FftwComplex);
type ExecC2r = unsafe extern "C" fn(FftwPlan, *mut FftwComplex, *mut f64);
type DestroyPlan = unsafe extern "C" fn(FftwPlan);
// Guru split-array planning/execution (docs/dev/BACKLOG.md S1 item 6, Phase 0) — same
// library, separate re/im `double*` pointers instead of interleaved
// `fftw_complex`. Only the rank-1 signatures used by the 1-D SoA plan types
// below are declared; add 3-D variants when a 3-D SoA caller (free-space
// geometry) actually needs them.
type PlanGuruSplitDft1d = unsafe extern "C" fn(
    c_int,
    *const FftwIoDim,
    c_int,
    *const FftwIoDim,
    *mut f64,
    *mut f64,
    *mut f64,
    *mut f64,
    c_uint,
) -> FftwPlan;
type PlanGuruSplitDftR2c1d = unsafe extern "C" fn(
    c_int,
    *const FftwIoDim,
    c_int,
    *const FftwIoDim,
    *mut f64,
    *mut f64,
    *mut f64,
    c_uint,
) -> FftwPlan;
type PlanGuruSplitDftC2r1d = unsafe extern "C" fn(
    c_int,
    *const FftwIoDim,
    c_int,
    *const FftwIoDim,
    *mut f64,
    *mut f64,
    *mut f64,
    c_uint,
) -> FftwPlan;
type ExecSplitDft = unsafe extern "C" fn(FftwPlan, *mut f64, *mut f64, *mut f64, *mut f64);
type ExecSplitDftR2c = unsafe extern "C" fn(FftwPlan, *mut f64, *mut f64, *mut f64);
type ExecSplitDftC2r = unsafe extern "C" fn(FftwPlan, *mut f64, *mut f64, *mut f64);
// `int fftw_import_wisdom_from_filename(const char*)` / `int
// fftw_export_wisdom_to_filename(const char*)` — both return nonzero on
// success (FFTW's own convention, unlike most of this file's 0=success FFI).
type ImportWisdom = unsafe extern "C" fn(*const libc::c_char) -> c_int;
type ExportWisdom = unsafe extern "C" fn(*const libc::c_char) -> c_int;
// `void fftw_plan_with_nthreads(int)` / `int fftw_planner_nthreads(void)` —
// process-global state (same library instance Julia's FFTW.jl already
// loaded, see this module's doc). Used to force single-threaded planning
// for the 1-D per-column plans below: FFTW's "execute is reentrant against
// one shared plan with distinct buffers" guarantee only holds for plans
// planned with nthreads=1 — a plan baked with nthreads>1 (which is exactly
// what happens if planned while Julia's `Utils.FFTWthreads()` has already
// raised the process-global thread count, e.g. `JULIA_NUM_THREADS=auto` in
// CI) internally dispatches to FFTW's own worker pool on every execute, and
// concurrent execute calls on such a plan from multiple rayon workers
// deadlock (see docs/dev/BACKLOG.md's native-radial-threading hang postmortem).
type PlanWithNthreads = unsafe extern "C" fn(c_int);
type PlannerNthreads = unsafe extern "C" fn() -> c_int;
// `int fftw_init_threads(void)` — FFTW's own precondition for using
// `fftw_plan_with_nthreads` at all: must be called (successfully, nonzero
// return) exactly once per process before planning the first
// multi-threaded plan (docs/dev/BACKLOG.md S2 item 4, `RealFft3d`/
// `ComplexFft3d` threading). On the FFTW_jll build this crate targets, the
// symbol lives directly in the combined `libfftw3.so` (no separate
// `libfftw3_threads`/`libfftw3_omp` to `dlopen` — verified via `nm -D` on
// the artifact Julia's `FFTW.jl` resolves); if a future build ships it
// split out, `Library::sym` simply won't find it here and every 3-D plan
// silently falls back to single-threaded planning (see `with_nthreads_plan`) —
// never a hard error, matching this file's existing best-effort convention
// for `import_wisdom`/`export_wisdom`/`plan_with_nthreads` above.
type InitThreads = unsafe extern "C" fn() -> c_int;

/// Loaded FFTW API + the live library handle (kept alive while the API exists).
pub struct FftwApi {
    _lib: Library,
    plan_dft_1d: PlanDft1d,
    plan_r2c_1d: PlanR2c1d,
    plan_c2r_1d: PlanC2r1d,
    plan_r2c_3d: PlanR2c3d,
    plan_c2r_3d: PlanC2r3d,
    plan_dft_3d: PlanDft3d,
    exec_dft: ExecDft,
    exec_r2c: ExecR2c,
    exec_c2r: ExecC2r,
    destroy_plan: DestroyPlan,
    import_wisdom: Option<ImportWisdom>,
    export_wisdom: Option<ExportWisdom>,
    plan_with_nthreads: Option<PlanWithNthreads>,
    planner_nthreads: Option<PlannerNthreads>,
    init_threads: Option<InitThreads>,
    plan_guru_split_dft_1d: PlanGuruSplitDft1d,
    plan_guru_split_dft_r2c_1d: PlanGuruSplitDftR2c1d,
    plan_guru_split_dft_c2r_1d: PlanGuruSplitDftC2r1d,
    exec_split_dft: ExecSplitDft,
    exec_split_dft_r2c: ExecSplitDftR2c,
    exec_split_dft_c2r: ExecSplitDftC2r,
}

impl FftwApi {
    /// Load FFTW from an explicit path (e.g. `FFTW.FFTW_jll.libfftw3`), or — if
    /// `path` is `None` — try the platform default names on the loader path.
    pub fn load(path: Option<&str>) -> Result<Self, String> {
        let lib = unsafe {
            if let Some(p) = path {
                Library::load(Path::new(p))?
            } else {
                let mut last = String::from("no FFTW library name succeeded");
                let mut found = None;
                for name in default_names() {
                    match Library::load(Path::new(name)) {
                        Ok(l) => {
                            found = Some(l);
                            break;
                        }
                        Err(e) => last = e,
                    }
                }
                found.ok_or(last)?
            }
        };

        macro_rules! sym {
            ($name:literal, $ty:ty) => {{
                let p = unsafe { lib.sym($name) }
                    .ok_or_else(|| format!("FFTW symbol not found: {}", $name))?;
                unsafe { std::mem::transmute::<*mut c_void, $ty>(p) }
            }};
        }

        let plan_dft_1d = sym!("fftw_plan_dft_1d", PlanDft1d);
        let plan_r2c_1d = sym!("fftw_plan_dft_r2c_1d", PlanR2c1d);
        let plan_c2r_1d = sym!("fftw_plan_dft_c2r_1d", PlanC2r1d);
        let plan_r2c_3d = sym!("fftw_plan_dft_r2c_3d", PlanR2c3d);
        let plan_c2r_3d = sym!("fftw_plan_dft_c2r_3d", PlanC2r3d);
        let plan_dft_3d = sym!("fftw_plan_dft_3d", PlanDft3d);
        let exec_dft = sym!("fftw_execute_dft", ExecDft);
        let exec_r2c = sym!("fftw_execute_dft_r2c", ExecR2c);
        let exec_c2r = sym!("fftw_execute_dft_c2r", ExecC2r);
        let destroy_plan = sym!("fftw_destroy_plan", DestroyPlan);
        // Optional (S1 item 1, docs/dev/BACKLOG.md): every standard FFTW3 build
        // exports these, but lookup failure here should never block plan
        // creation (the whole feature is a planning-time speedup, not a
        // correctness dependency) — `None` just means `import`/`export`
        // silently no-op below.
        let import_wisdom = unsafe { lib.sym("fftw_import_wisdom_from_filename") }
            .map(|p| unsafe { std::mem::transmute::<*mut c_void, ImportWisdom>(p) });
        let export_wisdom = unsafe { lib.sym("fftw_export_wisdom_to_filename") }
            .map(|p| unsafe { std::mem::transmute::<*mut c_void, ExportWisdom>(p) });
        // Optional for the same reason: absence just means we can't force
        // single-threaded planning (older/non-threaded FFTW build), so the
        // 1-D per-column plans below fall back to whatever the ambient
        // process-global thread count is — a latent deadlock risk under
        // multi-threaded Julia, but not a hard dependency for plan creation.
        let plan_with_nthreads = unsafe { lib.sym("fftw_plan_with_nthreads") }
            .map(|p| unsafe { std::mem::transmute::<*mut c_void, PlanWithNthreads>(p) });
        let planner_nthreads = unsafe { lib.sym("fftw_planner_nthreads") }
            .map(|p| unsafe { std::mem::transmute::<*mut c_void, PlannerNthreads>(p) });
        // Optional, same best-effort convention: absence just means the 3-D
        // free-space plan (docs/dev/BACKLOG.md S2 item 4) can never be
        // multi-threaded on this build — `with_nthreads_plan` below falls
        // back to `with_single_threaded_plan` in that case.
        let init_threads = unsafe { lib.sym("fftw_init_threads") }
            .map(|p| unsafe { std::mem::transmute::<*mut c_void, InitThreads>(p) });

        let plan_guru_split_dft_1d = sym!("fftw_plan_guru_split_dft", PlanGuruSplitDft1d);
        let plan_guru_split_dft_r2c_1d =
            sym!("fftw_plan_guru_split_dft_r2c", PlanGuruSplitDftR2c1d);
        let plan_guru_split_dft_c2r_1d =
            sym!("fftw_plan_guru_split_dft_c2r", PlanGuruSplitDftC2r1d);
        let exec_split_dft = sym!("fftw_execute_split_dft", ExecSplitDft);
        let exec_split_dft_r2c = sym!("fftw_execute_split_dft_r2c", ExecSplitDftR2c);
        let exec_split_dft_c2r = sym!("fftw_execute_split_dft_c2r", ExecSplitDftC2r);

        Ok(FftwApi {
            _lib: lib,
            plan_dft_1d,
            plan_r2c_1d,
            plan_c2r_1d,
            plan_r2c_3d,
            plan_c2r_3d,
            plan_dft_3d,
            exec_dft,
            exec_r2c,
            exec_c2r,
            destroy_plan,
            import_wisdom,
            export_wisdom,
            plan_guru_split_dft_1d,
            plan_guru_split_dft_r2c_1d,
            plan_guru_split_dft_c2r_1d,
            exec_split_dft,
            exec_split_dft_r2c,
            exec_split_dft_c2r,
            plan_with_nthreads,
            planner_nthreads,
            init_threads,
        })
    }

    /// Run `f` (a plan-creation closure) with FFTW's process-global thread
    /// count forced to 1, restoring whatever it was before on the way out.
    /// Must be called with `PLANNER_LOCK` already held (planning — and this
    /// thread-count state, which is planning-time-only — are equally
    /// not-safe-for-concurrent-callers). See `PlanWithNthreads`'s doc for why
    /// every 1-D per-column plan needs this.
    fn with_single_threaded_plan<T>(&self, f: impl FnOnce() -> T) -> T {
        let (set, get) = match (self.plan_with_nthreads, self.planner_nthreads) {
            (Some(s), Some(g)) => (s, g),
            _ => return f(),
        };
        let prev = unsafe { get() };
        unsafe { set(1) };
        let result = f();
        unsafe { set(if prev > 0 { prev } else { 1 }) };
        result
    }

    /// Best-effort, process-wide, call-exactly-once wrapper around
    /// `fftw_init_threads()` — docs/dev/BACKLOG.md S2 item 4. FFTW requires this
    /// to be called (and to succeed, nonzero return) before any
    /// multi-threaded plan is created; calling it more than once per
    /// process is not part of FFTW's documented contract, so a process-global
    /// `OnceLock` makes repeated `RealFft3d`/`ComplexFft3d` construction
    /// (one `NativeSim` per `solve`) call the real symbol at most once.
    /// Returns `false` (never panics) if the symbol is missing or the call
    /// itself fails — both are silent-fallback conditions, not errors: the
    /// caller (`with_nthreads_plan`) treats either as "plan single-threaded
    /// instead."
    fn ensure_threads_initialized(&self) -> bool {
        static INIT_THREADS_OK: OnceLock<bool> = OnceLock::new();
        *INIT_THREADS_OK.get_or_init(|| match self.init_threads {
            Some(f) => unsafe { f() != 0 },
            None => false,
        })
    }

    /// Run `f` (a plan-creation closure) with FFTW's process-global thread
    /// count forced to `n`, restoring whatever it was before on the way out.
    /// Symmetric counterpart to `with_single_threaded_plan` above (same
    /// `PLANNER_LOCK`-held precondition, same restore-previous-value
    /// discipline) — the `n<=1` and "no threading support on this build"
    /// cases both degrade to exactly `with_single_threaded_plan`'s behavior,
    /// so callers never need to branch themselves.
    ///
    /// **Only for the 3-D free-space plans** (`RealFft3d`/`ComplexFft3d`,
    /// docs/dev/BACKLOG.md S2 item 4). Do **not** use this for the 1-D
    /// per-column plan types (`ComplexFft1d`/`RealFft1d`/`SplitComplexFft1d`/
    /// `SplitRealFft1d`) — those are `Sync` and executed concurrently from
    /// multiple rayon workers against **one shared plan**; a plan baked with
    /// FFTW's own nthreads>1 dispatches internally to FFTW's worker pool on
    /// every `fftw_execute*` call, and concurrent `fftw_execute*` calls
    /// against such a plan from separate Rust threads deadlock (see this
    /// module's `ComplexFft1d`/`RealFft1d` `Sync` doc, and the
    /// native-radial-threading hang this repo already hit once). The 3-D
    /// free-space plans are safe to build this way for the opposite reason:
    /// `rhs_free`/`rhs_free_env` (`native.rs`) call `forward`/`inverse` on
    /// them from exactly one thread, never concurrently from rayon workers —
    /// so `RealFft3d`/`ComplexFft3d` deliberately do **not** implement `Sync`
    /// (contrast `ComplexFft1d`/`RealFft1d` just above), and a single
    /// `fftw_execute_dft_r2c`/`_c2r` call on an nthreads>1 plan fans out to
    /// FFTW's own worker pool internally and blocks the *one* calling thread
    /// until they finish — there is no concurrent Rust-side access to race
    /// or deadlock against.
    fn with_nthreads_plan<T>(&self, n: usize, f: impl FnOnce() -> T) -> T {
        if n <= 1 || !self.ensure_threads_initialized() {
            return self.with_single_threaded_plan(f);
        }
        let (set, get) = match (self.plan_with_nthreads, self.planner_nthreads) {
            (Some(s), Some(g)) => (s, g),
            _ => return f(),
        };
        let prev = unsafe { get() };
        unsafe { set(n as c_int) };
        let result = f();
        unsafe { set(if prev > 0 { prev } else { 1 }) };
        result
    }

    /// Load previously-saved planner wisdom from `path` — docs/dev/BACKLOG.md S1
    /// item 1. Best-effort: a missing file, a symbol-lookup miss at `load`
    /// time, or a malformed wisdom file all just mean "no wisdom available
    /// yet" (returns `false`), never an error — planning still works from
    /// scratch, just without the speedup. Call before creating any plans
    /// (`fftw_import_wisdom_from_filename` only affects plans created after
    /// it runs).
    pub fn import_wisdom_from_filename(&self, path: &str) -> bool {
        let f = match self.import_wisdom {
            Some(f) => f,
            None => return false,
        };
        let Ok(c_path) = CString::new(path) else {
            return false;
        };
        let _guard = PLANNER_LOCK.lock().unwrap();
        unsafe { f(c_path.as_ptr()) != 0 }
    }

    /// Save the process's current planner wisdom (accumulated across every
    /// plan created so far, not just this call's caller) to `path` —
    /// docs/dev/BACKLOG.md S1 item 1. Best-effort, same as `import_wisdom_from_filename`.
    pub fn export_wisdom_to_filename(&self, path: &str) -> bool {
        let f = match self.export_wisdom {
            Some(f) => f,
            None => return false,
        };
        let Ok(c_path) = CString::new(path) else {
            return false;
        };
        let _guard = PLANNER_LOCK.lock().unwrap();
        unsafe { f(c_path.as_ptr()) != 0 }
    }
}

/// A complex↔complex 1-D plan pair (EnvGrid `fft`/`ifft`), length `n`.
///
/// FFTW transforms are **unnormalized**: `ifft(fft(x)) == n*x`. The caller
/// applies the `1/n` (or Luna's `copy_scale!`) factor — never the plan.
pub struct ComplexFft1d {
    n: usize,
    fwd: FftwPlan,
    inv: FftwPlan,
    destroy_plan: DestroyPlan,
    exec_dft: ExecDft,
}

impl ComplexFft1d {
    pub fn new(api: &FftwApi, n: usize, flags: c_uint) -> Self {
        // Scratch arrays only define the plan's array kind/size; with
        // FFTW_UNALIGNED the plan is reusable on any buffer via the new-array
        // execute variant. FFTW_ESTIMATE does not clobber these during planning.
        let mut a = vec![[0.0f64; 2]; n];
        let mut b = vec![[0.0f64; 2]; n];
        let f = flags | FFTW_UNALIGNED;
        let _guard = PLANNER_LOCK.lock().unwrap();
        let (fwd, inv) = api.with_single_threaded_plan(|| unsafe {
            let fwd =
                (api.plan_dft_1d)(n as c_int, a.as_mut_ptr(), b.as_mut_ptr(), FFTW_FORWARD, f);
            let inv =
                (api.plan_dft_1d)(n as c_int, a.as_mut_ptr(), b.as_mut_ptr(), FFTW_BACKWARD, f);
            (fwd, inv)
        });
        ComplexFft1d {
            n,
            fwd,
            inv,
            destroy_plan: api.destroy_plan,
            exec_dft: api.exec_dft,
        }
    }

    /// Forward transform `out = fft(inp)` (unnormalized).
    pub fn forward(&self, inp: &mut [Complex<f64>], out: &mut [Complex<f64>]) {
        assert_eq!(inp.len(), self.n);
        assert_eq!(out.len(), self.n);
        unsafe {
            (self.exec_dft)(
                self.fwd,
                inp.as_mut_ptr() as *mut FftwComplex,
                out.as_mut_ptr() as *mut FftwComplex,
            );
        }
    }

    /// Inverse transform `out = ifft_unnormalized(inp)` (caller divides by `n`).
    pub fn inverse(&self, inp: &mut [Complex<f64>], out: &mut [Complex<f64>]) {
        assert_eq!(inp.len(), self.n);
        assert_eq!(out.len(), self.n);
        unsafe {
            (self.exec_dft)(
                self.inv,
                inp.as_mut_ptr() as *mut FftwComplex,
                out.as_mut_ptr() as *mut FftwComplex,
            );
        }
    }
}

impl Drop for ComplexFft1d {
    fn drop(&mut self) {
        let _guard = PLANNER_LOCK.lock().unwrap();
        unsafe {
            (self.destroy_plan)(self.fwd);
            (self.destroy_plan)(self.inv);
        }
    }
}

/// Safe: `forward`/`inverse` only ever call `fftw_execute_dft` — this
/// file's own module doc states FFTW's contract that `fftw_execute*` (only
/// `fftw_plan_*` is unsafe to call concurrently) is reentrant/thread-safe
/// when invoked against one shared plan with **distinct** buffer
/// arguments, which is exactly how docs/dev/BACKLOG.md S2 (threading the native
/// RHS, `native.rs`'s `rhs_radial`) uses this from multiple rayon workers
/// — each worker's `&mut [Complex<f64>]` chunk is a disjoint slice of the
/// caller's own column-major buffer. This guarantee only holds for plans
/// created with FFTW's own internal thread count forced to 1 (`new` does
/// this via `with_single_threaded_plan`) — a plan baked with nthreads>1
/// dispatches to FFTW's own worker pool on every execute, and concurrent
/// execute calls on such a plan deadlock (see that function's doc). The raw
/// `FftwPlan`/function-pointer fields otherwise block the auto-derived
/// `Sync` Rust would normally infer were absent.
unsafe impl Sync for ComplexFft1d {}

/// A real↔complex 1-D plan pair (RealGrid `rfft`/`irfft`).
/// Time length `n` (real), spectral length `n/2+1` (complex).
pub struct RealFft1d {
    n: usize,
    nspec: usize,
    r2c: FftwPlan,
    c2r: FftwPlan,
    destroy_plan: DestroyPlan,
    exec_r2c: ExecR2c,
    exec_c2r: ExecC2r,
}

impl RealFft1d {
    pub fn new(api: &FftwApi, n: usize, flags: c_uint) -> Self {
        let nspec = n / 2 + 1;
        let mut tbuf = vec![0.0f64; n];
        let mut sbuf = vec![[0.0f64; 2]; nspec];
        let f = flags | FFTW_UNALIGNED;
        let _guard = PLANNER_LOCK.lock().unwrap();
        // c2r destroys its input by default; PRESERVE_INPUT keeps the spectrum
        // intact (1-D c2r supports it). Matches the safe out-of-place pattern.
        let (r2c, c2r) = api.with_single_threaded_plan(|| unsafe {
            let r2c = (api.plan_r2c_1d)(n as c_int, tbuf.as_mut_ptr(), sbuf.as_mut_ptr(), f);
            let c2r = (api.plan_c2r_1d)(
                n as c_int,
                sbuf.as_mut_ptr(),
                tbuf.as_mut_ptr(),
                f | FFTW_PRESERVE_INPUT,
            );
            (r2c, c2r)
        });
        RealFft1d {
            n,
            nspec,
            r2c,
            c2r,
            destroy_plan: api.destroy_plan,
            exec_r2c: api.exec_r2c,
            exec_c2r: api.exec_c2r,
        }
    }

    pub fn nspec(&self) -> usize {
        self.nspec
    }

    /// `spec = rfft(time)` (unnormalized), `spec.len() == n/2+1`.
    pub fn forward(&self, time: &mut [f64], spec: &mut [Complex<f64>]) {
        assert_eq!(time.len(), self.n);
        assert_eq!(spec.len(), self.nspec);
        unsafe {
            (self.exec_r2c)(
                self.r2c,
                time.as_mut_ptr(),
                spec.as_mut_ptr() as *mut FftwComplex,
            );
        }
    }

    /// `time = irfft_unnormalized(spec)` (caller divides by `n`).
    pub fn inverse(&self, spec: &mut [Complex<f64>], time: &mut [f64]) {
        assert_eq!(spec.len(), self.nspec);
        assert_eq!(time.len(), self.n);
        unsafe {
            (self.exec_c2r)(
                self.c2r,
                spec.as_mut_ptr() as *mut FftwComplex,
                time.as_mut_ptr(),
            );
        }
    }
}

impl Drop for RealFft1d {
    fn drop(&mut self) {
        let _guard = PLANNER_LOCK.lock().unwrap();
        unsafe {
            (self.destroy_plan)(self.r2c);
            (self.destroy_plan)(self.c2r);
        }
    }
}

/// Safe for the same reason as `ComplexFft1d`'s `Sync` impl above —
/// `forward`/`inverse` only call `fftw_execute_dft_r2c`/`_c2r`, which
/// FFTW documents as thread-safe against one shared plan with distinct
/// buffers.
unsafe impl Sync for RealFft1d {}

/// A real↔complex 3-D plan pair (`TransFree`'s `plan_rfft(x, (1,2,3))` —
/// RealGrid free-space, transform spans all three axes: time + 2 transverse).
///
/// Buffers are Julia column-major `(n_t, n_y, n_x)` (`n_t` fastest-varying).
/// FFTW's basic-interface dimension list is given slowest→fastest, so the
/// constructor passes `(n_x, n_y, n_t)` — **reversed** — to align FFTW's
/// fastest dimension with Julia's `n_t` axis; verified against
/// `FFTW.rfft(x,(1,2,3))`/`irfft` on a fixed array (`fftw.rs` unit test)
/// before this was trusted, not assumed from the row/column-major rule alone.
/// The conjugate-symmetric halving lands on `n_t` (→ `n_t/2+1`), matching
/// Julia's `size(rfft(x,(1,2,3))) == (n_t÷2+1, n_y, n_x)`.
///
/// **Multi-dim c2r destroys its input** (unlike 1-D c2r, `PRESERVE_INPUT` is
/// not supported for rank>1 c2r in FFTW) — callers must copy the spectrum
/// into scratch before calling `inverse`, exactly like every other native
/// RHS in this port already does before its inverse transform.
///
/// **Threading (docs/dev/BACKLOG.md S2 item 4):** `new`'s `nthreads` argument
/// bakes FFTW's own internal thread count into this plan (via
/// `with_nthreads_plan`, isolated from every 1-D plan type in this file —
/// see that method's doc). Deliberately **not** `Sync` — see the struct-level
/// note above `with_nthreads_plan`; the threading here is internal to a
/// single `fftw_execute_dft_r2c`/`_c2r` call, not exposed as concurrent
/// Rust-side access.
pub struct RealFft3d {
    n_t: usize,
    n_y: usize,
    n_x: usize,
    nspec: usize,
    r2c: FftwPlan,
    c2r: FftwPlan,
    destroy_plan: DestroyPlan,
    exec_r2c: ExecR2c,
    exec_c2r: ExecC2r,
}

impl RealFft3d {
    /// `nthreads` — FFTW's own internal thread count for this plan (`<=1`
    /// or no threaded-FFTW support on this build both mean "plan
    /// single-threaded", see `with_nthreads_plan`). Pass the native sim's
    /// `n_threads` (docs/dev/BACKLOG.md S2 item 4); pass `1` for every other
    /// caller (e.g. this file's own unit tests) to keep prior behavior.
    pub fn new(
        api: &FftwApi,
        n_t: usize,
        n_y: usize,
        n_x: usize,
        flags: c_uint,
        nthreads: usize,
    ) -> Self {
        let nspec = n_t / 2 + 1;
        let mut tbuf = vec![0.0f64; n_t * n_y * n_x];
        let mut sbuf = vec![[0.0f64; 2]; nspec * n_y * n_x];
        let f = flags | FFTW_UNALIGNED;
        let _guard = PLANNER_LOCK.lock().unwrap();
        let (r2c, c2r) = api.with_nthreads_plan(nthreads, || unsafe {
            #[cfg(test)]
            tests::observe_planner(api);
            let r2c = (api.plan_r2c_3d)(
                n_x as c_int,
                n_y as c_int,
                n_t as c_int,
                tbuf.as_mut_ptr(),
                sbuf.as_mut_ptr(),
                f,
            );
            let c2r = (api.plan_c2r_3d)(
                n_x as c_int,
                n_y as c_int,
                n_t as c_int,
                sbuf.as_mut_ptr(),
                tbuf.as_mut_ptr(),
                f,
            );
            (r2c, c2r)
        });
        RealFft3d {
            n_t,
            n_y,
            n_x,
            nspec,
            r2c,
            c2r,
            destroy_plan: api.destroy_plan,
            exec_r2c: api.exec_r2c,
            exec_c2r: api.exec_c2r,
        }
    }

    pub fn nspec(&self) -> usize {
        self.nspec
    }

    /// `spec = rfft(time, (1,2,3))` (unnormalized), column-major `(nspec, n_y, n_x)`.
    pub fn forward(&self, time: &mut [f64], spec: &mut [Complex<f64>]) {
        assert_eq!(time.len(), self.n_t * self.n_y * self.n_x);
        assert_eq!(spec.len(), self.nspec * self.n_y * self.n_x);
        unsafe {
            (self.exec_r2c)(
                self.r2c,
                time.as_mut_ptr(),
                spec.as_mut_ptr() as *mut FftwComplex,
            );
        }
    }

    /// `time = irfft_unnormalized(spec, (1,2,3))` (caller divides by
    /// `n_t*n_y*n_x`). **Destroys `spec`** — copy first if the caller still
    /// needs it (see struct doc).
    pub fn inverse(&self, spec: &mut [Complex<f64>], time: &mut [f64]) {
        assert_eq!(spec.len(), self.nspec * self.n_y * self.n_x);
        assert_eq!(time.len(), self.n_t * self.n_y * self.n_x);
        unsafe {
            (self.exec_c2r)(
                self.c2r,
                spec.as_mut_ptr() as *mut FftwComplex,
                time.as_mut_ptr(),
            );
        }
    }
}

impl Drop for RealFft3d {
    fn drop(&mut self) {
        let _guard = PLANNER_LOCK.lock().unwrap();
        unsafe {
            (self.destroy_plan)(self.r2c);
            (self.destroy_plan)(self.c2r);
        }
    }
}

/// A complex↔complex 3-D plan pair (`TransFree`'s `plan_fft(x, (1,2,3))` —
/// EnvGrid free-space, Phase D.3). Same buffer/dimension-order convention as
/// [`RealFft3d`]: Julia column-major `(n_t, n_y, n_x)`, FFTW dims passed
/// reversed as `(n_x, n_y, n_t)`. Unlike `RealFft3d`'s r2c/c2r pair, both
/// directions here are full-length (no conjugate-symmetric halving) and a
/// single `fftw_plan_dft_3d` per direction (FFTW_FORWARD/FFTW_BACKWARD)
/// suffices — c2c multi-dim plans support `FFTW_PRESERVE_INPUT` with
/// `FFTW_ESTIMATE`/`FFTW_MEASURE` (unlike c2r), but callers still treat the
/// input as scratch to match every other native RHS's copy-before-inverse
/// convention in this port.
///
/// **Threading:** same `nthreads`/`with_nthreads_plan`/non-`Sync` design as
/// [`RealFft3d`] — see that struct's threading note.
pub struct ComplexFft3d {
    n_t: usize,
    n_y: usize,
    n_x: usize,
    fwd: FftwPlan,
    inv: FftwPlan,
    destroy_plan: DestroyPlan,
    exec_dft: ExecDft,
}

impl ComplexFft3d {
    /// `nthreads` — see [`RealFft3d::new`]'s doc for the argument's meaning
    /// and the caller convention (native sim's `n_threads`, or `1` to keep
    /// prior single-threaded behavior).
    pub fn new(
        api: &FftwApi,
        n_t: usize,
        n_y: usize,
        n_x: usize,
        flags: c_uint,
        nthreads: usize,
    ) -> Self {
        let ntot = n_t * n_y * n_x;
        let mut a = vec![[0.0f64; 2]; ntot];
        let mut b = vec![[0.0f64; 2]; ntot];
        let f = flags | FFTW_UNALIGNED;
        let _guard = PLANNER_LOCK.lock().unwrap();
        let (fwd, inv) = api.with_nthreads_plan(nthreads, || unsafe {
            #[cfg(test)]
            tests::observe_planner(api);
            let fwd = (api.plan_dft_3d)(
                n_x as c_int,
                n_y as c_int,
                n_t as c_int,
                a.as_mut_ptr(),
                b.as_mut_ptr(),
                FFTW_FORWARD,
                f,
            );
            let inv = (api.plan_dft_3d)(
                n_x as c_int,
                n_y as c_int,
                n_t as c_int,
                a.as_mut_ptr(),
                b.as_mut_ptr(),
                FFTW_BACKWARD,
                f,
            );
            (fwd, inv)
        });
        ComplexFft3d {
            n_t,
            n_y,
            n_x,
            fwd,
            inv,
            destroy_plan: api.destroy_plan,
            exec_dft: api.exec_dft,
        }
    }

    /// `out = fft(inp, (1,2,3))` (unnormalized).
    pub fn forward(&self, inp: &mut [Complex<f64>], out: &mut [Complex<f64>]) {
        let ntot = self.n_t * self.n_y * self.n_x;
        assert_eq!(inp.len(), ntot);
        assert_eq!(out.len(), ntot);
        unsafe {
            (self.exec_dft)(
                self.fwd,
                inp.as_mut_ptr() as *mut FftwComplex,
                out.as_mut_ptr() as *mut FftwComplex,
            );
        }
    }

    /// `out = ifft_unnormalized(inp, (1,2,3))` (caller divides by `n_t*n_y*n_x`).
    pub fn inverse(&self, inp: &mut [Complex<f64>], out: &mut [Complex<f64>]) {
        let ntot = self.n_t * self.n_y * self.n_x;
        assert_eq!(inp.len(), ntot);
        assert_eq!(out.len(), ntot);
        unsafe {
            (self.exec_dft)(
                self.inv,
                inp.as_mut_ptr() as *mut FftwComplex,
                out.as_mut_ptr() as *mut FftwComplex,
            );
        }
    }
}

impl Drop for ComplexFft3d {
    fn drop(&mut self) {
        let _guard = PLANNER_LOCK.lock().unwrap();
        unsafe {
            (self.destroy_plan)(self.fwd);
            (self.destroy_plan)(self.inv);
        }
    }
}

/// A complex↔complex 1-D plan pair on **split (SoA) buffers** — separate
/// contiguous `re`/`im` `f64` arrays instead of interleaved `Complex<f64>`.
/// docs/dev/BACKLOG.md S1 item 6, Phase 0: enables the native-port resident field to
/// move to SoA layout without paying an interleave/deinterleave tax at every
/// FFT round-trip. Same unnormalized-transform convention as
/// [`ComplexFft1d`] — the caller applies the `1/n` factor, never the plan.
pub struct SplitComplexFft1d {
    n: usize,
    fwd: FftwPlan,
    inv: FftwPlan,
    destroy_plan: DestroyPlan,
    exec_split_dft: ExecSplitDft,
}

impl SplitComplexFft1d {
    pub fn new(api: &FftwApi, n: usize, flags: c_uint) -> Self {
        let dims = [FftwIoDim {
            n: n as c_int,
            is_: 1,
            os: 1,
        }];
        let mut ar = vec![0.0f64; n];
        let mut ai = vec![0.0f64; n];
        let mut br = vec![0.0f64; n];
        let mut bi = vec![0.0f64; n];
        let f = flags | FFTW_UNALIGNED;
        let _guard = PLANNER_LOCK.lock().unwrap();
        // `fftw_plan_guru_split_dft` has no explicit sign argument — per
        // FFTW's own documentation, the backward (unnormalized inverse)
        // transform is obtained from the same primitive by swapping the
        // real/imaginary pointers on **both** input and output (equivalent
        // to conjugating twice), not just the output. Plan-creation buffer
        // contents are irrelevant under FFTW_ESTIMATE (never measured), so
        // reusing the same dummy scratch with swapped argument order is
        // sufficient to fix the plan's sign; execution must swap the same
        // way (see `inverse`).
        let (fwd, inv) = api.with_single_threaded_plan(|| unsafe {
            let fwd = (api.plan_guru_split_dft_1d)(
                1,
                dims.as_ptr(),
                0,
                std::ptr::null(),
                ar.as_mut_ptr(),
                ai.as_mut_ptr(),
                br.as_mut_ptr(),
                bi.as_mut_ptr(),
                f,
            );
            let inv = (api.plan_guru_split_dft_1d)(
                1,
                dims.as_ptr(),
                0,
                std::ptr::null(),
                ai.as_mut_ptr(),
                ar.as_mut_ptr(),
                bi.as_mut_ptr(),
                br.as_mut_ptr(),
                f,
            );
            (fwd, inv)
        });
        SplitComplexFft1d {
            n,
            fwd,
            inv,
            destroy_plan: api.destroy_plan,
            exec_split_dft: api.exec_split_dft,
        }
    }

    /// Forward transform: `(out_re,out_im) = fft(in_re,in_im)` (unnormalized).
    pub fn forward(
        &self,
        in_re: &mut [f64],
        in_im: &mut [f64],
        out_re: &mut [f64],
        out_im: &mut [f64],
    ) {
        assert_eq!(in_re.len(), self.n);
        assert_eq!(in_im.len(), self.n);
        assert_eq!(out_re.len(), self.n);
        assert_eq!(out_im.len(), self.n);
        unsafe {
            (self.exec_split_dft)(
                self.fwd,
                in_re.as_mut_ptr(),
                in_im.as_mut_ptr(),
                out_re.as_mut_ptr(),
                out_im.as_mut_ptr(),
            );
        }
    }

    /// Inverse transform: `(out_re,out_im) = ifft_unnormalized(in_re,in_im)`
    /// (caller divides by `n`).
    pub fn inverse(
        &self,
        in_re: &mut [f64],
        in_im: &mut [f64],
        out_re: &mut [f64],
        out_im: &mut [f64],
    ) {
        assert_eq!(in_re.len(), self.n);
        assert_eq!(in_im.len(), self.n);
        assert_eq!(out_re.len(), self.n);
        assert_eq!(out_im.len(), self.n);
        // Plan was built with both input and output pointers swapped for
        // the backward direction (see `new`) — execution must pass the same
        // full swap, not just the output.
        unsafe {
            (self.exec_split_dft)(
                self.inv,
                in_im.as_mut_ptr(),
                in_re.as_mut_ptr(),
                out_im.as_mut_ptr(),
                out_re.as_mut_ptr(),
            );
        }
    }
}

impl Drop for SplitComplexFft1d {
    fn drop(&mut self) {
        let _guard = PLANNER_LOCK.lock().unwrap();
        unsafe {
            (self.destroy_plan)(self.fwd);
            (self.destroy_plan)(self.inv);
        }
    }
}

/// A real↔complex 1-D plan pair on split (SoA) spectral buffers — real time
/// array unchanged (`f64`, already "SoA" trivially), spectral output/input
/// as separate `re`/`im` arrays instead of interleaved `Complex<f64>`.
/// docs/dev/BACKLOG.md S1 item 6, Phase 0.
pub struct SplitRealFft1d {
    n: usize,
    nspec: usize,
    r2c: FftwPlan,
    c2r: FftwPlan,
    destroy_plan: DestroyPlan,
    exec_split_dft_r2c: ExecSplitDftR2c,
    exec_split_dft_c2r: ExecSplitDftC2r,
}

impl SplitRealFft1d {
    pub fn new(api: &FftwApi, n: usize, flags: c_uint) -> Self {
        let nspec = n / 2 + 1;
        let dims = [FftwIoDim {
            n: n as c_int,
            is_: 1,
            os: 1,
        }];
        let mut tbuf = vec![0.0f64; n];
        let mut sr = vec![0.0f64; nspec];
        let mut si = vec![0.0f64; nspec];
        let f = flags | FFTW_UNALIGNED;
        let _guard = PLANNER_LOCK.lock().unwrap();
        // 1-D split c2r does support PRESERVE_INPUT, matching RealFft1d's
        // AoS c2r plan (see that struct's own comment) — keep parity so a
        // caller that reuses the spectrum after inverse isn't broken.
        let (r2c, c2r) = api.with_single_threaded_plan(|| unsafe {
            let r2c = (api.plan_guru_split_dft_r2c_1d)(
                1,
                dims.as_ptr(),
                0,
                std::ptr::null(),
                tbuf.as_mut_ptr(),
                sr.as_mut_ptr(),
                si.as_mut_ptr(),
                f,
            );
            let c2r = (api.plan_guru_split_dft_c2r_1d)(
                1,
                dims.as_ptr(),
                0,
                std::ptr::null(),
                sr.as_mut_ptr(),
                si.as_mut_ptr(),
                tbuf.as_mut_ptr(),
                f | FFTW_PRESERVE_INPUT,
            );
            (r2c, c2r)
        });
        SplitRealFft1d {
            n,
            nspec,
            r2c,
            c2r,
            destroy_plan: api.destroy_plan,
            exec_split_dft_r2c: api.exec_split_dft_r2c,
            exec_split_dft_c2r: api.exec_split_dft_c2r,
        }
    }

    pub fn nspec(&self) -> usize {
        self.nspec
    }

    /// `(spec_re,spec_im) = rfft(time)` (unnormalized), each length `n/2+1`.
    pub fn forward(&self, time: &mut [f64], spec_re: &mut [f64], spec_im: &mut [f64]) {
        assert_eq!(time.len(), self.n);
        assert_eq!(spec_re.len(), self.nspec);
        assert_eq!(spec_im.len(), self.nspec);
        unsafe {
            (self.exec_split_dft_r2c)(
                self.r2c,
                time.as_mut_ptr(),
                spec_re.as_mut_ptr(),
                spec_im.as_mut_ptr(),
            );
        }
    }

    /// `time = irfft_unnormalized(spec_re,spec_im)` (caller divides by `n`).
    pub fn inverse(&self, spec_re: &mut [f64], spec_im: &mut [f64], time: &mut [f64]) {
        assert_eq!(spec_re.len(), self.nspec);
        assert_eq!(spec_im.len(), self.nspec);
        assert_eq!(time.len(), self.n);
        unsafe {
            (self.exec_split_dft_c2r)(
                self.c2r,
                spec_re.as_mut_ptr(),
                spec_im.as_mut_ptr(),
                time.as_mut_ptr(),
            );
        }
    }
}

impl Drop for SplitRealFft1d {
    fn drop(&mut self) {
        let _guard = PLANNER_LOCK.lock().unwrap();
        unsafe {
            (self.destroy_plan)(self.r2c);
            (self.destroy_plan)(self.c2r);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::transforms::tests::{close, dft};
    use num_complex::Complex64 as C;
    use std::cell::Cell;

    const POISON: C = C::new(f64::NAN, f64::NAN);

    fn try_api() -> Option<FftwApi> {
        let path = std::env::var("AMALTHEA_FFTW_LIB").ok();
        match FftwApi::load(path.as_deref()) {
            Ok(api) => Some(api),
            Err(e) if path.is_some() => panic!("cannot load requested FFTW {path:?}: {e}"),
            Err(e) => {
                eprintln!(
                    "skip {}: no system FFTW ({e})",
                    std::thread::current().name().unwrap_or("FFTW test")
                );
                None
            }
        }
    }

    #[test]
    fn c2c_roundtrip() {
        let Some(api) = try_api() else { return };
        for n in [15, 16] {
            let plan = ComplexFft1d::new(&api, n, FFTW_ESTIMATE);
            let mut x: Vec<_> = (0..n)
                .map(|i| C::new((i as f64).sin(), (0.3 * i as f64).cos()))
                .collect();
            let orig = x.clone();
            let mut spec = vec![POISON; n];
            let mut back = vec![POISON; n];
            plan.forward(&mut x, &mut spec);
            assert_eq!(x, orig);
            close(&spec, &dft(&orig, false));
            plan.inverse(&mut spec, &mut back);
            for i in 0..n {
                assert!(
                    (back[i] / n as f64 - orig[i]).norm() < 1e-13,
                    "c2c {n}, {i}"
                );
            }
        }
    }

    #[test]
    fn r2c_roundtrip() {
        let Some(api) = try_api() else { return };
        for n in [31, 32] {
            let plan = RealFft1d::new(&api, n, FFTW_ESTIMATE);
            let mut t: Vec<_> = (0..n).map(|i| (0.5 * i as f64).sin()).collect();
            let orig = t.clone();
            assert_eq!(plan.nspec(), n / 2 + 1);
            let mut spec = vec![POISON; plan.nspec()];
            let mut back = vec![f64::NAN; n];
            plan.forward(&mut t, &mut spec);
            assert_eq!(t, orig);
            let expected = dft(
                &orig.iter().copied().map(C::from).collect::<Vec<_>>(),
                false,
            );
            close(&spec, &expected[..plan.nspec()]);
            plan.inverse(&mut spec, &mut back);
            for i in 0..n {
                assert!((back[i] / n as f64 - orig[i]).abs() < 1e-13, "r2c {n}, {i}");
            }
        }
    }

    // FFTW.fft(reshape(ComplexF64.(1:24), 4,3,2), (1,2,3)) in Julia,
    // with the last temporal bin omitted for rfft. Round trips alone
    // cannot distinguish a transposed pair of plans (MATH §3.4).
    fn check_julia_spectrum(spec: &[C], nt: usize) {
        assert_eq!(spec.len(), nt * 3 * 2);
        for (idx, &value) in spec.iter().enumerate() {
            let bin = (idx % nt, idx / nt % 3, idx / (nt * 3));
            let expected = match bin {
                (0, 0, 0) => C::new(300., 0.),
                (1, 0, 0) => C::new(-12., 12.),
                (2, 0, 0) => C::new(-12., 0.),
                (3, 0, 0) => C::new(-12., -12.),
                (0, 1, 0) => C::new(-48., 27.712812921102035),
                (0, 2, 0) => C::new(-48., -27.712812921102035),
                (0, 0, 1) => C::new(-144., 0.),
                _ => C::default(),
            };
            assert!(
                (value - expected).norm() < 1e-13,
                "bin {bin:?}: {value} vs {expected}"
            );
        }
    }

    #[test]
    fn r2c_3d_matches_julia_reference() {
        let Some(api) = try_api() else { return };
        let plan = RealFft3d::new(&api, 4, 3, 2, FFTW_ESTIMATE, 1);
        assert_eq!(plan.nspec(), 3);
        let mut x: Vec<_> = (1..=24).map(f64::from).collect();
        let orig = x.clone();
        let mut spec = vec![POISON; 18];
        plan.forward(&mut x, &mut spec);
        assert_eq!(x, orig);
        check_julia_spectrum(&spec, 3);
        let mut back = vec![f64::NAN; 24];
        plan.inverse(&mut spec, &mut back);
        for i in 0..24 {
            assert!(
                (back[i] / 24. - orig[i]).abs() < 1e-13,
                "r2c_3d roundtrip at {i}"
            );
        }
    }

    #[test]
    fn c2c_3d_matches_julia_reference() {
        let Some(api) = try_api() else { return };
        let plan = ComplexFft3d::new(&api, 4, 3, 2, FFTW_ESTIMATE, 1);
        let mut x: Vec<_> = (1..=24).map(|v| C::from(v as f64)).collect();
        let orig = x.clone();
        let mut spec = vec![POISON; 24];
        plan.forward(&mut x, &mut spec);
        assert_eq!(x, orig);
        check_julia_spectrum(&spec, 4);
        let mut back = vec![POISON; 24];
        plan.inverse(&mut spec, &mut back);
        for i in 0..24 {
            assert!(
                (back[i] / 24. - orig[i]).norm() < 1e-13,
                "c2c_3d roundtrip at {i}"
            );
        }
    }

    fn same_bits(a: f64, b: f64, i: usize) {
        assert!(a.is_finite() && b.is_finite(), "nonfinite result at {i}");
        assert_eq!(a.to_bits(), b.to_bits(), "sample {i}: {a} vs {b}");
    }

    fn compare_split(real: &[f64], imag: &[f64], aos: &[C]) {
        assert_eq!(real.len(), aos.len());
        assert_eq!(imag.len(), aos.len());
        for (i, z) in aos.iter().enumerate() {
            same_bits(real[i], z.re, i);
            same_bits(imag[i], z.im, i);
        }
    }

    // S1 item 6 requires exact interleaved/split agreement in both directions.
    #[test]
    fn split_c2c_matches_aos_c2c() {
        let Some(api) = try_api() else { return };
        let n = 16;
        let x: Vec<C> = (0..n)
            .map(|i| C::new((i as f64).sin(), (0.3 * i as f64).cos()))
            .collect();

        let aos_plan = ComplexFft1d::new(&api, n, FFTW_ESTIMATE);
        let mut aos_in = x.clone();
        let mut aos_fwd = vec![POISON; n];
        aos_plan.forward(&mut aos_in, &mut aos_fwd);
        let mut aos_back = vec![POISON; n];

        let split_plan = SplitComplexFft1d::new(&api, n, FFTW_ESTIMATE);
        let (mut in_re, mut in_im): (Vec<f64>, Vec<f64>) = x.iter().map(|c| (c.re, c.im)).collect();
        let mut fwd_re = vec![f64::NAN; n];
        let mut fwd_im = vec![f64::NAN; n];
        split_plan.forward(&mut in_re, &mut in_im, &mut fwd_re, &mut fwd_im);
        compare_split(&fwd_re, &fwd_im, &aos_fwd);
        aos_plan.inverse(&mut aos_fwd, &mut aos_back);
        let mut back_re = vec![f64::NAN; n];
        let mut back_im = vec![f64::NAN; n];
        split_plan.inverse(&mut fwd_re, &mut fwd_im, &mut back_re, &mut back_im);
        compare_split(&back_re, &back_im, &aos_back);
    }

    #[test]
    fn split_r2c_matches_aos_r2c() {
        let Some(api) = try_api() else { return };
        let n = 32;
        let t: Vec<f64> = (0..n).map(|i| (0.5 * i as f64).sin()).collect();

        let aos_plan = RealFft1d::new(&api, n, FFTW_ESTIMATE);
        let mut aos_t = t.clone();
        let mut aos_spec = vec![POISON; aos_plan.nspec()];
        aos_plan.forward(&mut aos_t, &mut aos_spec);
        let mut aos_back = vec![f64::NAN; n];

        let split_plan = SplitRealFft1d::new(&api, n, FFTW_ESTIMATE);
        let mut split_t = t.clone();
        assert_eq!(split_plan.nspec(), aos_plan.nspec());
        let mut spec_re = vec![f64::NAN; split_plan.nspec()];
        let mut spec_im = vec![f64::NAN; split_plan.nspec()];
        split_plan.forward(&mut split_t, &mut spec_re, &mut spec_im);
        compare_split(&spec_re, &spec_im, &aos_spec);
        aos_plan.inverse(&mut aos_spec, &mut aos_back);
        let mut back = vec![f64::NAN; n];
        split_plan.inverse(&mut spec_re, &mut spec_im, &mut back);
        for i in 0..n {
            same_bits(back[i], aos_back[i], i);
        }
    }

    thread_local! {
        static OBSERVED: Cell<Option<c_int>> = const { Cell::new(None) };
    }

    // Called inside the constructor with PLANNER_LOCK held. Observing the
    // setting here detects a hardcoded 1 even if the output is identical.
    pub(super) fn observe_planner(api: &FftwApi) {
        OBSERVED.set(api.planner_nthreads.map(|get| unsafe { get() }));
    }

    fn checked_plan<P>(api: &FftwApi, threads: usize, build: impl FnOnce(usize) -> P) -> P {
        let current = || {
            let _lock = PLANNER_LOCK.lock().unwrap();
            api.planner_nthreads.map(|get| unsafe { get() })
        };
        let previous = current();
        OBSERVED.take();
        let plan = build(threads);
        let observed = OBSERVED.take();
        if api.plan_with_nthreads.is_some() && previous.is_some() && api.init_threads.is_some() {
            assert_eq!(observed, Some(threads as c_int));
            assert_eq!(
                current(),
                previous.map(|n| n.max(1)),
                "planner setting leaked"
            );
            eprintln!("FFTW planner confirmed {threads} thread(s)");
        } else {
            assert_eq!(observed, previous.map(|n| n.max(1)));
            eprintln!("FFTW thread controls unavailable, checking fallback for {threads}");
        }
        plan
    }

    // Large enough to allow threaded FFTW decomposition. These are
    // configuration and exact numerical checks, not throughput measurements.
    const NT: usize = 2048;
    const NY: usize = 64;
    const NX: usize = 64;
    const LEN: usize = NT * NY * NX;

    fn same_spectrum(one: &[C], four: &[C]) {
        assert_eq!(one.len(), four.len());
        for (i, (a, b)) in one.iter().zip(four).enumerate() {
            same_bits(a.re, b.re, i);
            same_bits(a.im, b.im, i);
        }
    }

    #[test]
    fn r2c_3d_threaded_matches_single_threaded() {
        let Some(api) = try_api() else { return };
        let build = |threads| RealFft3d::new(&api, NT, NY, NX, FFTW_ESTIMATE, threads);
        let one = checked_plan(&api, 1, build);
        let four = checked_plan(&api, 4, build);
        assert_eq!(one.nspec(), NT / 2 + 1);
        assert_eq!(four.nspec(), one.nspec());
        let x: Vec<_> = (0..LEN)
            .map(|i| ((i as f64) * 0.0003125).sin() + 0.5 * ((i as f64) * 0.00021).cos())
            .collect();
        let mut a = x.clone();
        let mut b = x.clone();
        let mut spec1 = vec![POISON; one.nspec() * NY * NX];
        let mut spec4 = vec![POISON; spec1.len()];
        one.forward(&mut a, &mut spec1);
        four.forward(&mut b, &mut spec4);
        same_spectrum(&spec1, &spec4);
        a.fill(f64::NAN);
        b.fill(f64::NAN);
        one.inverse(&mut spec1, &mut a);
        four.inverse(&mut spec4, &mut b);
        for i in 0..LEN {
            same_bits(a[i], b[i], i);
            assert!(
                (a[i] / LEN as f64 - x[i]).abs() < 1e-13,
                "r2c roundtrip at {i}"
            );
        }
    }

    #[test]
    fn c2c_3d_threaded_matches_single_threaded() {
        let Some(api) = try_api() else { return };
        let build = |threads| ComplexFft3d::new(&api, NT, NY, NX, FFTW_ESTIMATE, threads);
        let one = checked_plan(&api, 1, build);
        let four = checked_plan(&api, 4, build);
        let x: Vec<_> = (0..LEN)
            .map(|i| {
                C::new(
                    ((i as f64) * 0.0003125).sin(),
                    0.5 * ((i as f64) * 0.00021).cos(),
                )
            })
            .collect();
        let mut a = x.clone();
        let mut b = x.clone();
        let mut spec1 = vec![POISON; LEN];
        let mut spec4 = vec![POISON; LEN];
        one.forward(&mut a, &mut spec1);
        four.forward(&mut b, &mut spec4);
        same_spectrum(&spec1, &spec4);
        a.fill(POISON);
        b.fill(POISON);
        one.inverse(&mut spec1, &mut a);
        four.inverse(&mut spec4, &mut b);
        same_spectrum(&a, &b);
        for i in 0..LEN {
            assert!(
                (a[i] / LEN as f64 - x[i]).norm() < 1e-13,
                "c2c roundtrip at {i}"
            );
        }
    }
}
