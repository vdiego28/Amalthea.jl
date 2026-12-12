use num_complex::Complex;
use std::ffi::CString;
use std::path::{Path, PathBuf};
use std::sync::OnceLock;

// HDF5 Constants
pub const H5F_ACC_RDONLY: libc::c_uint = 0x0000;
pub const H5F_ACC_RDWR: libc::c_uint = 0x0001;
pub const H5F_ACC_TRUNC: libc::c_uint = 0x0002;
pub const H5F_ACC_EXCL: libc::c_uint = 0x0004;
pub const H5P_DEFAULT: i64 = 0;
pub const H5S_ALL: i64 = 0;
pub const H5S_UNLIMITED: u64 = u64::MAX;
// HDF5 datatype class enum: INTEGER=0, FLOAT=1, TIME=2, STRING=3, BITFIELD=4,
// OPAQUE=5, COMPOUND=6. (Previously mis-defined as 3 = STRING, which turned the
// `h5t_complex` compound into a 16-byte string type — latent because the scan
// queue only writes ints and Julia writes complex via HDF5.jl; first exercised
// by `scan_write_point`. See BACKLOG.md S6 item 2.)
pub const H5T_COMPOUND: libc::c_int = 6;

// Dynamic API structure loaded at runtime
#[allow(non_snake_case)]
pub struct Hdf5Api {
    pub H5open: unsafe extern "C" fn() -> libc::c_int,
    pub H5close: unsafe extern "C" fn() -> libc::c_int,
    pub H5Fopen: unsafe extern "C" fn(*const libc::c_char, libc::c_uint, i64) -> i64,
    pub H5Fcreate: unsafe extern "C" fn(*const libc::c_char, libc::c_uint, i64, i64) -> i64,
    pub H5Fclose: unsafe extern "C" fn(i64) -> libc::c_int,
    pub H5Gcreate2: unsafe extern "C" fn(i64, *const libc::c_char, i64, i64, i64) -> i64,
    pub H5Gopen2: unsafe extern "C" fn(i64, *const libc::c_char, i64) -> i64,
    pub H5Gclose: unsafe extern "C" fn(i64) -> libc::c_int,
    pub H5Dcreate2: unsafe extern "C" fn(i64, *const libc::c_char, i64, i64, i64, i64, i64) -> i64,
    pub H5Dopen2: unsafe extern "C" fn(i64, *const libc::c_char, i64) -> i64,
    pub H5Dwrite: unsafe extern "C" fn(i64, i64, i64, i64, i64, *const libc::c_void) -> libc::c_int,
    pub H5Dread: unsafe extern "C" fn(i64, i64, i64, i64, i64, *mut libc::c_void) -> libc::c_int,
    pub H5Dclose: unsafe extern "C" fn(i64) -> libc::c_int,
    pub H5Dget_space: unsafe extern "C" fn(i64) -> i64,
    pub H5Screate_simple: unsafe extern "C" fn(libc::c_int, *const u64, *const u64) -> i64,
    pub H5Sget_simple_extent_ndims: unsafe extern "C" fn(i64) -> libc::c_int,
    pub H5Sget_simple_extent_dims: unsafe extern "C" fn(i64, *mut u64, *mut u64) -> libc::c_int,
    pub H5Sget_simple_extent_npoints: unsafe extern "C" fn(i64) -> i64,
    pub H5Sclose: unsafe extern "C" fn(i64) -> libc::c_int,
    pub H5Tcopy: unsafe extern "C" fn(i64) -> i64,
    pub H5Tclose: unsafe extern "C" fn(i64) -> libc::c_int,
    pub H5Tcreate: unsafe extern "C" fn(libc::c_int, libc::size_t) -> i64,
    pub H5Tinsert: unsafe extern "C" fn(i64, *const libc::c_char, libc::size_t, i64) -> libc::c_int,
    pub H5Dset_extent: unsafe extern "C" fn(i64, *const u64) -> libc::c_int,
    pub H5Lexists: unsafe extern "C" fn(i64, *const libc::c_char, i64) -> libc::c_int,

    // Datatype cache
    pub h5t_native_double: i64,
    pub h5t_native_int: i64,
    pub h5t_complex: i64,
}

struct Library {
    handle: *mut std::ffi::c_void,
}

impl Library {
    unsafe fn load(path: &Path) -> Result<Self, String> {
        #[cfg(unix)]
        {
            // Moved inside the unix block so Windows doesn't complain about it
            let path_str = path.to_string_lossy();
            let c_path = CString::new(path_str.as_ref()).map_err(|e| e.to_string())?;
            let handle =
                unsafe { libc::dlopen(c_path.as_ptr(), libc::RTLD_NOW | libc::RTLD_GLOBAL) };
            if handle.is_null() {
                let err = unsafe { libc::dlerror() };
                let err_msg = if err.is_null() {
                    "Unknown dlopen error".to_string()
                } else {
                    // Added std::ffi:: here since we removed the global import
                    unsafe { std::ffi::CStr::from_ptr(err).to_string_lossy().into_owned() }
                };
                return Err(err_msg);
            }
            Ok(Self { handle })
        }
        #[cfg(windows)]
        {
            use std::os::windows::ffi::OsStrExt;
            let path_os = path.as_os_str();
            let mut wide: Vec<u16> = path_os.encode_wide().collect();
            wide.push(0);
            unsafe extern "system" {
                fn LoadLibraryW(lpLibFileName: *const u16) -> *mut std::ffi::c_void;
                fn GetLastError() -> u32;
            }
            let handle = unsafe { LoadLibraryW(wide.as_ptr()) };
            if handle.is_null() {
                let err_code = unsafe { GetLastError() };
                return Err(format!("Windows error code: {}", err_code));
            }
            Ok(Self { handle })
        }
    }

    unsafe fn get_symbol(&self, name: &str) -> Option<*mut std::ffi::c_void> {
        let c_name = CString::new(name).ok()?;
        #[cfg(unix)]
        {
            let ptr = unsafe { libc::dlsym(self.handle, c_name.as_ptr()) };
            if ptr.is_null() { None } else { Some(ptr) }
        }
        #[cfg(windows)]
        {
            unsafe extern "system" {
                fn GetProcAddress(
                    hModule: *mut std::ffi::c_void,
                    lpProcName: *const libc::c_char,
                ) -> *mut std::ffi::c_void;
            }
            let ptr = unsafe { GetProcAddress(self.handle, c_name.as_ptr()) };
            if ptr.is_null() { None } else { Some(ptr) }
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
                    fn FreeLibrary(hModule: *mut std::ffi::c_void) -> libc::c_int;
                }
                FreeLibrary(self.handle);
            }
        }
    }
}

fn find_hdf5_lib_path() -> Option<PathBuf> {
    // 1. Check user override environment variable
    if let Ok(val) = std::env::var("AMALTHEA_HDF5_LIB") {
        let p = PathBuf::from(val);
        if p.exists() {
            return Some(p);
        }
    }

    let (_ext, names) = if cfg!(target_os = "macos") {
        (
            "dylib",
            vec![
                "libhdf5.dylib",
                "libhdf5.310.dylib",
                "libhdf5.200.dylib",
                "libhdf5.103.dylib",
                "libhdf5.100.dylib",
                "libhdf5.10.dylib",
            ],
        )
    } else if cfg!(windows) {
        ("dll", vec!["hdf5.dll", "libhdf5.dll", "libhdf5-0.dll"])
    } else {
        (
            "so",
            vec![
                "libhdf5.so",
                "libhdf5.so.310",
                "libhdf5.so.200",
                "libhdf5.so.103",
                "libhdf5.so.100",
                "libhdf5.so.10",
            ],
        )
    };

    // 2. Try loading standard names from default system linker search paths
    for name in &names {
        unsafe {
            #[cfg(unix)]
            {
                if let Ok(c_name) = CString::new(*name) {
                    let handle = libc::dlopen(c_name.as_ptr(), libc::RTLD_LAZY);
                    if !handle.is_null() {
                        libc::dlclose(handle);
                        return Some(PathBuf::from(*name));
                    }
                }
            }
            #[cfg(windows)]
            {
                use std::os::windows::ffi::OsStrExt;
                let path_os = std::ffi::OsStr::new(*name);
                let mut wide: Vec<u16> = path_os.encode_wide().collect();
                wide.push(0);
                unsafe extern "system" {
                    fn LoadLibraryW(lpLibFileName: *const u16) -> *mut std::ffi::c_void;
                    fn FreeLibrary(hModule: *mut std::ffi::c_void) -> libc::c_int;
                }
                let handle = LoadLibraryW(wide.as_ptr());
                if !handle.is_null() {
                    FreeLibrary(handle);
                    return Some(PathBuf::from(*name));
                }
            }
        }
    }

    // 3. Search in ~/.julia/artifacts or Windows equivalent
    let home_var = if cfg!(windows) { "USERPROFILE" } else { "HOME" };
    if let Some(home) = std::env::var_os(home_var) {
        let artifacts_path = Path::new(&home).join(".julia/artifacts");
        if artifacts_path.exists()
            && let Ok(entries) = std::fs::read_dir(artifacts_path)
        {
            for entry in entries.flatten() {
                let sub_path = if cfg!(windows) { "bin" } else { "lib" };
                for name in &names {
                    let lib_path = entry.path().join(sub_path).join(name);
                    if lib_path.exists() {
                        return Some(lib_path);
                    }
                }
            }
        }
    }
    None
}

static HDF5_API: OnceLock<Result<Hdf5Api, String>> = OnceLock::new();

#[allow(non_snake_case)]
pub fn get_hdf5_api() -> Result<&'static Hdf5Api, String> {
    HDF5_API
        .get_or_init(|| {
            let path = find_hdf5_lib_path().ok_or_else(|| {
                let err_name = if cfg!(target_os = "macos") {
                    "libhdf5.dylib"
                } else if cfg!(windows) {
                    "hdf5.dll"
                } else {
                    "libhdf5.so"
                };
                format!(
                    "Could not locate {} in standard search paths or Julia's artifact cache.",
                    err_name
                )
            })?;

            unsafe {
                let lib = Library::load(&path).map_err(|err_msg| {
                    format!("Failed to load HDF5 library at {:?}: {}", path, err_msg)
                })?;

                macro_rules! load_sym {
                    ($sym:expr, $ty:ty) => {{
                        let ptr = lib
                            .get_symbol($sym)
                            .ok_or_else(|| format!("Failed to locate HDF5 symbol: {}", $sym))?;
                        std::mem::transmute::<*mut std::ffi::c_void, $ty>(ptr)
                    }};
                }

                let H5open = load_sym!("H5open", unsafe extern "C" fn() -> libc::c_int);
                let H5close = load_sym!("H5close", unsafe extern "C" fn() -> libc::c_int);
                let H5Fopen = load_sym!(
                    "H5Fopen",
                    unsafe extern "C" fn(*const libc::c_char, libc::c_uint, i64) -> i64
                );
                let H5Fcreate = load_sym!(
                    "H5Fcreate",
                    unsafe extern "C" fn(*const libc::c_char, libc::c_uint, i64, i64) -> i64
                );
                let H5Fclose = load_sym!("H5Fclose", unsafe extern "C" fn(i64) -> libc::c_int);
                let H5Gcreate2 = load_sym!(
                    "H5Gcreate2",
                    unsafe extern "C" fn(i64, *const libc::c_char, i64, i64, i64) -> i64
                );
                let H5Gopen2 = load_sym!(
                    "H5Gopen2",
                    unsafe extern "C" fn(i64, *const libc::c_char, i64) -> i64
                );
                let H5Gclose = load_sym!("H5Gclose", unsafe extern "C" fn(i64) -> libc::c_int);
                let H5Dcreate2 = load_sym!(
                    "H5Dcreate2",
                    unsafe extern "C" fn(i64, *const libc::c_char, i64, i64, i64, i64, i64) -> i64
                );
                let H5Dopen2 = load_sym!(
                    "H5Dopen2",
                    unsafe extern "C" fn(i64, *const libc::c_char, i64) -> i64
                );
                let H5Dwrite = load_sym!(
                    "H5Dwrite",
                    unsafe extern "C" fn(
                        i64,
                        i64,
                        i64,
                        i64,
                        i64,
                        *const libc::c_void,
                    ) -> libc::c_int
                );
                let H5Dread = load_sym!(
                    "H5Dread",
                    unsafe extern "C" fn(i64, i64, i64, i64, i64, *mut libc::c_void) -> libc::c_int
                );
                let H5Dclose = load_sym!("H5Dclose", unsafe extern "C" fn(i64) -> libc::c_int);
                let H5Dget_space = load_sym!("H5Dget_space", unsafe extern "C" fn(i64) -> i64);
                let H5Screate_simple = load_sym!(
                    "H5Screate_simple",
                    unsafe extern "C" fn(libc::c_int, *const u64, *const u64) -> i64
                );
                let H5Sclose = load_sym!("H5Sclose", unsafe extern "C" fn(i64) -> libc::c_int);
                let H5Sget_simple_extent_ndims = load_sym!(
                    "H5Sget_simple_extent_ndims",
                    unsafe extern "C" fn(i64) -> libc::c_int
                );
                let H5Sget_simple_extent_dims = load_sym!(
                    "H5Sget_simple_extent_dims",
                    unsafe extern "C" fn(i64, *mut u64, *mut u64) -> libc::c_int
                );
                let H5Sget_simple_extent_npoints = load_sym!(
                    "H5Sget_simple_extent_npoints",
                    unsafe extern "C" fn(i64) -> i64
                );
                let H5Tcopy = load_sym!("H5Tcopy", unsafe extern "C" fn(i64) -> i64);
                let H5Tclose = load_sym!("H5Tclose", unsafe extern "C" fn(i64) -> libc::c_int);
                let H5Tcreate = load_sym!(
                    "H5Tcreate",
                    unsafe extern "C" fn(libc::c_int, libc::size_t) -> i64
                );
                let H5Tinsert = load_sym!(
                    "H5Tinsert",
                    unsafe extern "C" fn(
                        i64,
                        *const libc::c_char,
                        libc::size_t,
                        i64,
                    ) -> libc::c_int
                );
                let H5Dset_extent = load_sym!(
                    "H5Dset_extent",
                    unsafe extern "C" fn(i64, *const u64) -> libc::c_int
                );
                let H5Lexists = load_sym!(
                    "H5Lexists",
                    unsafe extern "C" fn(i64, *const libc::c_char, i64) -> libc::c_int
                );

                let h5t_native_double_ptr = load_sym!("H5T_NATIVE_DOUBLE_g", *const i64);
                let h5t_native_int_ptr = load_sym!("H5T_NATIVE_INT_g", *const i64);

                // These globals are initialized by H5open. Julia may already
                // have opened HDF5, but a standalone Rust process has not.
                if H5open() < 0 {
                    return Err("Failed to initialize HDF5".to_string());
                }
                let h5t_native_double = *h5t_native_double_ptr;
                let h5t_native_int = *h5t_native_int_ptr;
                if h5t_native_double < 0 || h5t_native_int < 0 {
                    return Err("HDF5 native datatypes are not initialized".to_string());
                }

                let h5t_complex = H5Tcreate(H5T_COMPOUND, 16);
                if h5t_complex < 0 {
                    return Err("Failed to create HDF5 complex datatype".to_string());
                }
                let r_name = CString::new("r").unwrap();
                let i_name = CString::new("i").unwrap();
                if H5Tinsert(h5t_complex, r_name.as_ptr(), 0, h5t_native_double) < 0
                    || H5Tinsert(h5t_complex, i_name.as_ptr(), 8, h5t_native_double) < 0
                {
                    H5Tclose(h5t_complex);
                    return Err("Failed to define HDF5 complex datatype members".to_string());
                }

                std::mem::forget(lib);

                Ok(Hdf5Api {
                    H5open,
                    H5close,
                    H5Fopen,
                    H5Fcreate,
                    H5Fclose,
                    H5Gcreate2,
                    H5Gopen2,
                    H5Gclose,
                    H5Dcreate2,
                    H5Dopen2,
                    H5Dwrite,
                    H5Dread,
                    H5Dclose,
                    H5Dget_space,
                    H5Screate_simple,
                    H5Sclose,
                    H5Sget_simple_extent_ndims,
                    H5Sget_simple_extent_dims,
                    H5Sget_simple_extent_npoints,
                    H5Tcopy,
                    H5Tclose,
                    H5Tcreate,
                    H5Tinsert,
                    H5Dset_extent,
                    H5Lexists,
                    h5t_native_double,
                    h5t_native_int,
                    h5t_complex,
                })
            }
        })
        .as_ref()
        .map_err(|e| e.clone())
}

// OnceLock serializes startup. Serialize subsequent calls too, since the
// dynamically loaded library can be a non-thread-safe build. Never hold
// this lock while waiting for a file lock or calling a user closure.
fn hdf5_call<T>(call: impl FnOnce() -> T) -> T {
    static LOCK: std::sync::Mutex<()> = std::sync::Mutex::new(());
    let _guard = LOCK.lock().unwrap_or_else(|e| e.into_inner());
    call()
}

fn check_close(status: libc::c_int, object: &str) -> Result<(), String> {
    if status < 0 {
        return Err(format!("Failed to close HDF5 {object}"));
    }
    Ok(())
}

pub struct Hdf5Writer {
    pub file_id: i64,
    api: &'static Hdf5Api,
}

struct Dataspace {
    id: i64,
    api: &'static Hdf5Api,
}

impl Dataspace {
    fn close(mut self) -> Result<(), String> {
        let id = std::mem::replace(&mut self.id, -1);
        check_close(
            unsafe { hdf5_call(|| (self.api.H5Sclose)(id)) },
            "dataspace",
        )
    }

    fn checked_dimensions(self) -> Result<Vec<u64>, String> {
        let dims = self.dimensions()?;
        self.close()?;
        Ok(dims)
    }

    fn dataset(api: &'static Hdf5Api, dset_id: i64) -> Result<Self, String> {
        let id = unsafe { hdf5_call(|| (api.H5Dget_space)(dset_id)) };
        if id < 0 {
            return Err("Failed to get dataset dataspace".to_string());
        }
        Ok(Self { id, api })
    }

    fn simple(api: &'static Hdf5Api, dims: &[u64], maxdims: &[u64]) -> Result<Self, String> {
        // HDF5 supports ranks 0 (scalar) through H5S_MAX_RANK (32).
        if dims.len() != maxdims.len() || dims.len() > 32 {
            return Err("Invalid dataspace dimension-array lengths".to_string());
        }
        let id = unsafe {
            hdf5_call(|| {
                (api.H5Screate_simple)(dims.len() as libc::c_int, dims.as_ptr(), maxdims.as_ptr())
            })
        };
        if id < 0 {
            return Err("Failed to create dataspace".to_string());
        }
        Ok(Self { id, api })
    }

    fn dimensions(&self) -> Result<Vec<u64>, String> {
        let rank = unsafe { hdf5_call(|| (self.api.H5Sget_simple_extent_ndims)(self.id)) };
        if !(0..=32).contains(&rank) {
            return Err("Failed to get dataspace rank".to_string());
        }
        let mut dims = vec![0; rank as usize];
        let result = unsafe {
            hdf5_call(|| {
                (self.api.H5Sget_simple_extent_dims)(
                    self.id,
                    dims.as_mut_ptr(),
                    std::ptr::null_mut(),
                )
            })
        };
        if result != rank {
            return Err("Failed to get dataspace dimensions".to_string());
        }
        Ok(dims)
    }

    fn element_count(&self) -> Result<usize, String> {
        let count = unsafe { hdf5_call(|| (self.api.H5Sget_simple_extent_npoints)(self.id)) };
        usize::try_from(count).map_err(|_| "Invalid dataspace element count".to_string())
    }
}

impl Drop for Dataspace {
    fn drop(&mut self) {
        if self.id >= 0 {
            unsafe {
                hdf5_call(|| (self.api.H5Sclose)(self.id));
            }
        }
    }
}

impl Hdf5Writer {
    pub fn open_or_create(fpath: &str) -> Result<Self, String> {
        let api = get_hdf5_api()?;
        let c_fpath = CString::new(fpath).map_err(|_| "Invalid filepath".to_string())?;
        unsafe {
            let file_id = hdf5_call(|| (api.H5Fopen)(c_fpath.as_ptr(), H5F_ACC_RDWR, H5P_DEFAULT));
            if file_id < 0 {
                let file_id = hdf5_call(|| {
                    (api.H5Fcreate)(c_fpath.as_ptr(), H5F_ACC_EXCL, H5P_DEFAULT, H5P_DEFAULT)
                });
                if file_id < 0 {
                    return Err(format!("Failed to open or create HDF5 file: {}", fpath));
                }
                return Ok(Self { file_id, api });
            }
            Ok(Self { file_id, api })
        }
    }

    pub fn open_existing(fpath: &str) -> Result<Self, String> {
        let api = get_hdf5_api()?;
        let c_fpath = CString::new(fpath).map_err(|_| "Invalid filepath".to_string())?;
        unsafe {
            let file_id = hdf5_call(|| (api.H5Fopen)(c_fpath.as_ptr(), H5F_ACC_RDWR, H5P_DEFAULT));
            if file_id < 0 {
                return Err(format!("Failed to open existing HDF5 file: {}", fpath));
            }
            Ok(Self { file_id, api })
        }
    }

    pub fn create_group(&self, name: &str) -> Result<i64, String> {
        let c_name = CString::new(name).map_err(|_| "Invalid group name".to_string())?;
        unsafe {
            let exists =
                hdf5_call(|| (self.api.H5Lexists)(self.file_id, c_name.as_ptr(), H5P_DEFAULT));
            if exists > 0 {
                let group_id =
                    hdf5_call(|| (self.api.H5Gopen2)(self.file_id, c_name.as_ptr(), H5P_DEFAULT));
                if group_id >= 0 {
                    return Ok(group_id);
                }
            }
            let group_id = hdf5_call(|| {
                (self.api.H5Gcreate2)(
                    self.file_id,
                    c_name.as_ptr(),
                    H5P_DEFAULT,
                    H5P_DEFAULT,
                    H5P_DEFAULT,
                )
            });
            if group_id < 0 {
                return Err(format!("Failed to create group: {}", name));
            }
            Ok(group_id)
        }
    }

    pub fn create_dataset_2d(
        &self,
        loc_id: i64,
        name: &str,
        dtype: i64,
        dims: &[u64],
        maxdims: &[u64],
    ) -> Result<i64, String> {
        let c_name = CString::new(name).map_err(|_| "Invalid dataset name".to_string())?;
        let space = Dataspace::simple(self.api, dims, maxdims)?;
        unsafe {
            let exists = hdf5_call(|| (self.api.H5Lexists)(loc_id, c_name.as_ptr(), H5P_DEFAULT));
            if exists < 0 {
                return Err(format!("Failed to check dataset: {}", name));
            }
            if exists > 0 {
                let dset_id =
                    hdf5_call(|| (self.api.H5Dopen2)(loc_id, c_name.as_ptr(), H5P_DEFAULT));
                if dset_id < 0 {
                    return Err(format!("Failed to open dataset: {}", name));
                }
                let validation = (|| {
                    self.validate_dataset_shape(dset_id, dims)?;
                    // Rank zero can describe a scalar or a null dataspace.
                    let existing = Dataspace::dataset(self.api, dset_id)?;
                    if existing.element_count()? != space.element_count()? {
                        return Err("Existing dataset element count differs".to_string());
                    }
                    existing.close()?;
                    space.close()
                })();
                if let Err(err) = validation {
                    let _ = self.close_dataset(dset_id);
                    return Err(err);
                }
                return Ok(dset_id);
            }
            let dset_id = hdf5_call(|| {
                (self.api.H5Dcreate2)(
                    loc_id,
                    c_name.as_ptr(),
                    dtype,
                    space.id,
                    H5P_DEFAULT,
                    H5P_DEFAULT,
                    H5P_DEFAULT,
                )
            });
            if dset_id < 0 {
                return Err(format!("Failed to create dataset: {}", name));
            }
            if let Err(err) = space.close() {
                let _ = self.close_dataset(dset_id);
                return Err(err);
            }
            Ok(dset_id)
        }
    }

    pub fn open_dataset_2d(&self, loc_id: i64, name: &str) -> Result<i64, String> {
        let c_name = CString::new(name).map_err(|_| "Invalid dataset name".to_string())?;
        unsafe {
            let exists = hdf5_call(|| (self.api.H5Lexists)(loc_id, c_name.as_ptr(), H5P_DEFAULT));
            if exists <= 0 {
                return Err(format!("Failed to open dataset: {}", name));
            }
            let dset_id = hdf5_call(|| (self.api.H5Dopen2)(loc_id, c_name.as_ptr(), H5P_DEFAULT));
            if dset_id < 0 {
                return Err(format!("Failed to open dataset: {}", name));
            }
            Ok(dset_id)
        }
    }

    pub(crate) fn dataset_exists(&self, name: &str) -> Result<bool, String> {
        let c_name = CString::new(name).map_err(|_| "Invalid dataset name".to_string())?;
        let exists = unsafe {
            hdf5_call(|| (self.api.H5Lexists)(self.file_id, c_name.as_ptr(), H5P_DEFAULT))
        };
        if exists < 0 {
            return Err(format!("Failed to check dataset: {}", name));
        }
        Ok(exists > 0)
    }

    pub fn with_existing_int_dataset_2d<T, F>(
        &self,
        name: &str,
        data: &mut [i32],
        mut op: F,
    ) -> Result<T, String>
    where
        F: FnMut(&Self, i64, &mut [i32]) -> Result<T, String>,
    {
        let dset_id = self.open_dataset_2d(self.file_id, name)?;
        let result = self
            .validate_dataset_shape(dset_id, &[data.len() as u64])
            .and_then(|()| op(self, dset_id, data));
        let closed = self.close_dataset(dset_id);
        result.and_then(|value| closed.map(|()| value))
    }

    fn validate_dataset_shape(&self, dset_id: i64, dims: &[u64]) -> Result<(), String> {
        let actual = Dataspace::dataset(self.api, dset_id)?.checked_dimensions()?;
        if actual != dims {
            return Err(format!(
                "Dataset dimensions {:?} differ from requested {:?}",
                actual, dims
            ));
        }
        Ok(())
    }

    fn transfer_spaces(&self, dset_id: i64, len: usize) -> Result<(Dataspace, Dataspace), String> {
        let file_space = Dataspace::dataset(self.api, dset_id)?;
        let count = file_space.element_count()?;
        if count != len {
            return Err(format!(
                "Dataset has {} elements but buffer has {}",
                count, len
            ));
        }
        let dims = [u64::try_from(len).map_err(|_| "Buffer length exceeds HDF5 limits")?];
        let memory_space = Dataspace::simple(self.api, &dims, &dims)?;
        // Bound memory independently of the file, even if its extent changes.
        Ok((memory_space, file_space))
    }

    pub fn write_dataset_f64(&self, dset_id: i64, data: &[f64]) -> Result<(), String> {
        let (memory_space, file_space) = self.transfer_spaces(dset_id, data.len())?;
        unsafe {
            let res = hdf5_call(|| {
                (self.api.H5Dwrite)(
                    dset_id,
                    self.api.h5t_native_double,
                    memory_space.id,
                    file_space.id,
                    H5P_DEFAULT,
                    data.as_ptr() as *const libc::c_void,
                )
            });
            if res < 0 {
                return Err("Failed to write double dataset".to_string());
            }
            memory_space.close().and(file_space.close())
        }
    }

    pub fn write_dataset_complex(&self, dset_id: i64, data: &[Complex<f64>]) -> Result<(), String> {
        let (memory_space, file_space) = self.transfer_spaces(dset_id, data.len())?;
        unsafe {
            let res = hdf5_call(|| {
                (self.api.H5Dwrite)(
                    dset_id,
                    self.api.h5t_complex,
                    memory_space.id,
                    file_space.id,
                    H5P_DEFAULT,
                    data.as_ptr() as *const libc::c_void,
                )
            });
            if res < 0 {
                return Err("Failed to write complex dataset".to_string());
            }
            memory_space.close().and(file_space.close())
        }
    }

    pub fn write_dataset_int(&self, dset_id: i64, data: &[i32]) -> Result<(), String> {
        let (memory_space, file_space) = self.transfer_spaces(dset_id, data.len())?;
        unsafe {
            let res = hdf5_call(|| {
                (self.api.H5Dwrite)(
                    dset_id,
                    self.api.h5t_native_int,
                    memory_space.id,
                    file_space.id,
                    H5P_DEFAULT,
                    data.as_ptr() as *const libc::c_void,
                )
            });
            if res < 0 {
                return Err("Failed to write int dataset".to_string());
            }
            memory_space.close().and(file_space.close())
        }
    }

    pub fn read_dataset_int(&self, dset_id: i64, data: &mut [i32]) -> Result<(), String> {
        let (memory_space, file_space) = self.transfer_spaces(dset_id, data.len())?;
        unsafe {
            let res = hdf5_call(|| {
                (self.api.H5Dread)(
                    dset_id,
                    self.api.h5t_native_int,
                    memory_space.id,
                    file_space.id,
                    H5P_DEFAULT,
                    data.as_mut_ptr() as *mut libc::c_void,
                )
            });
            if res < 0 {
                return Err("Failed to read int dataset".to_string());
            }
            memory_space.close().and(file_space.close())
        }
    }

    pub fn set_dataset_extent(&self, dset_id: i64, size: &[u64]) -> Result<(), String> {
        if Dataspace::dataset(self.api, dset_id)?
            .checked_dimensions()?
            .len()
            != size.len()
        {
            return Err("Dataset resize dimensions have the wrong rank".to_string());
        }
        unsafe {
            let res = hdf5_call(|| (self.api.H5Dset_extent)(dset_id, size.as_ptr()));
            if res < 0 {
                return Err("Failed to resize dataset".to_string());
            }
            Ok(())
        }
    }

    pub fn close_dataset(&self, dset_id: i64) -> Result<(), String> {
        check_close(
            unsafe { hdf5_call(|| (self.api.H5Dclose)(dset_id)) },
            "dataset",
        )
    }

    pub fn close_group(&self, group_id: i64) -> Result<(), String> {
        check_close(
            unsafe { hdf5_call(|| (self.api.H5Gclose)(group_id)) },
            "group",
        )
    }

    /// Complete pending writes before reporting success or releasing a queue lock.
    pub fn close(mut self) -> Result<(), String> {
        let id = std::mem::replace(&mut self.file_id, -1);
        let status = unsafe { hdf5_call(|| (self.api.H5Fclose)(id)) };
        #[cfg(test)]
        let status = if FAIL_NEXT_FILE_CLOSE.replace(false) {
            -1
        } else {
            status
        };
        check_close(status, "file")
    }

    /// Create an N-dimensional dataset whose `dims` are given in **Julia
    /// (column-major) order**.
    ///
    /// HDF5's C API is row-major while Julia is column-major; HDF5.jl bridges
    /// this by declaring the dataspace with the dimension list *reversed* and
    /// then writing the raw column-major buffer unchanged. We replicate that
    /// exactly so a dataset written here is read back by `HDF5.read` in Julia
    /// as the original array with no transpose. (Matching HDF5.jl rather than
    /// inventing our own layout is the whole point — see `scan_write_point`.)
    pub fn create_dataset_nd_julia(
        &self,
        loc_id: i64,
        name: &str,
        dtype: i64,
        julia_dims: &[u64],
    ) -> Result<i64, String> {
        let mut c_dims: Vec<u64> = julia_dims.iter().rev().copied().collect();
        if c_dims.is_empty() {
            // 0-D Julia array is not something we expect here; treat as scalar-ish 1-elem.
            c_dims.push(1);
        }
        self.create_dataset_2d(loc_id, name, dtype, &c_dims, &c_dims)
    }
}

/// Write one completed scan point's output arrays directly from native buffers
/// into an HDF5 file, producing the same on-disk layout HDF5.jl's `HDF5Output`
/// creates (groups `stats`/`meta`, a complex `yname` field dataset, and an f64
/// `tname` propagation-coordinate dataset).
///
/// `y_ptr` points to the field array's column-major `Complex<f64>` bytes with
/// shape `y_julia_dims` (Julia order, e.g. `(nω, nmodes, nz)`); `z_ptr` points
/// to `nz` `f64` propagation coordinates.
///
/// If `lock_path` is `Some`, the whole create+write sequence is performed while
/// holding the process-level `FlockLock` at that path — the same lock the scan
/// queue uses — so concurrent scan workers writing to a shared file serialise.
/// Per-scanidx output files (the common case) can pass `None`.
///
/// The file is created fresh (truncating any existing file), matching the
/// non-cache `HDF5Output` behaviour of writing a whole result in one shot.
#[allow(clippy::too_many_arguments)]
pub fn scan_write_point(
    fpath: &str,
    yname: &str,
    y: &[Complex<f64>],
    y_julia_dims: &[u64],
    tname: &str,
    z: &[f64],
    lock_path: Option<&str>,
) -> Result<(), String> {
    // Validate the field buffer length against the declared dims up front so a
    // caller mistake is a clean error, not an out-of-bounds HDF5 read.
    let expected = y_julia_dims
        .iter()
        .try_fold(1u64, |count, &dim| count.checked_mul(dim))
        .ok_or_else(|| "scan_write_point: dimension product overflow".to_string())?;
    if usize::try_from(expected).ok() != Some(y.len()) {
        return Err(format!(
            "scan_write_point: y length {} != product of dims {:?} = {}",
            y.len(),
            y_julia_dims,
            expected
        ));
    }
    if let Some(&last) = y_julia_dims.last() {
        if usize::try_from(last).ok() != Some(z.len()) {
            return Err(format!(
                "scan_write_point: last y dim {} != z length {}",
                last,
                z.len()
            ));
        }
    }

    // Optionally serialise the write behind the scan-queue-style file lock.
    let _lock_guard = match lock_path {
        Some(lp) => {
            let lock = crate::scans::FlockLock::new(lp)?;
            lock.lock()?;
            Some(LockGuard(lock))
        }
        None => None,
    };

    let api = get_hdf5_api()?;

    // Fresh file: remove any stale file so we never append into a half-written
    // or differently-shaped previous result.
    if std::path::Path::new(fpath).exists() {
        std::fs::remove_file(fpath).map_err(|e| {
            format!(
                "scan_write_point: failed to remove existing {}: {}",
                fpath, e
            )
        })?;
    }
    let writer = Hdf5Writer::open_or_create(fpath)?;

    // Skeleton groups so the file structure matches HDF5Output's.
    let stats_gid = writer.create_group("stats")?;
    writer.close_group(stats_gid)?;
    let meta_gid = writer.create_group("meta")?;
    writer.close_group(meta_gid)?;

    // Field dataset (complex compound {r,i}), Julia-ordered dims.
    let dset_y =
        writer.create_dataset_nd_julia(writer.file_id, yname, api.h5t_complex, y_julia_dims)?;
    let wres = writer.write_dataset_complex(dset_y, y);
    wres.and(writer.close_dataset(dset_y))?;

    // Propagation-coordinate dataset (f64, 1-D).
    let z_dims = [z.len() as u64];
    let dset_z = writer.create_dataset_2d(
        writer.file_id,
        tname,
        api.h5t_native_double,
        &z_dims,
        &z_dims,
    )?;
    let zres = writer.write_dataset_f64(dset_z, z);
    zres.and(writer.close_dataset(dset_z))?;

    writer.close()
}

/// RAII guard that releases a held `FlockLock` when dropped, so an early
/// `?`-return from `scan_write_point` still unlocks.
struct LockGuard(crate::scans::FlockLock);
impl Drop for LockGuard {
    fn drop(&mut self) {
        let _ = self.0.unlock();
    }
}

impl Drop for Hdf5Writer {
    fn drop(&mut self) {
        if self.file_id >= 0 {
            unsafe {
                hdf5_call(|| (self.api.H5Fclose)(self.file_id));
            }
        }
    }
}

#[cfg(test)]
thread_local! {
    pub(crate) static FAIL_NEXT_FILE_CLOSE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}
