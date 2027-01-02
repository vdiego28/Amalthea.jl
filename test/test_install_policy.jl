using TestItems

@testitem "Native installer platform policy" tags=[:rust] begin
    import Test: @test, @testset
    using Logging: NullLogger, with_logger
    using SHA: sha256

    include(joinpath(@__DIR__, "..", "deps", "build_platforms.jl"))

    @testset "published release triples" begin
        @test _target_triple(:Linux, :x86_64) == "x86_64-unknown-linux-gnu"
        @test _target_triple(:Linux, :aarch64) == "aarch64-unknown-linux-gnu"
        @test _target_triple(:Darwin, :aarch64) == "aarch64-apple-darwin"
        @test _target_triple(:NT, :x86_64) == "x86_64-pc-windows-msvc"
    end

    @testset "unsupported hosts fall back to source" begin
        @test _target_triple(:Darwin, :x86_64) === nothing
        @test _target_triple(:NT, :aarch64) === nothing
        @test _target_triple(:Linux, :armv7l) === nothing
        @test _target_triple(:FreeBSD, :x86_64) === nothing
    end

    @test _target_triple() == _target_triple(Sys.KERNEL, Sys.ARCH)

    @testset "CPU-only prebuilt selection" begin
        @test _cpu_prebuilt_allowed("off", "0")
        @test _cpu_prebuilt_allowed(" OFF ", "0")
        @test !_cpu_prebuilt_allowed("auto", "0")
        @test !_cpu_prebuilt_allowed("required", "0")
        @test !_cpu_prebuilt_allowed("off", "1")
        @test !_cpu_prebuilt_allowed("invalid", "0")
    end

    module Installer end

    function check_release(root)
        # Exercise the installed package layout, then the same tree with
        # a checkout marker. No network or compiled library is needed.
        rust = joinpath(root, "amalthea")
        release = mkdir(joinpath(root, "release files"))
        path = replace(release, '\\' => '/', '%' => "%25", ' ' => "%20", '#' => "%23", '?' => "%3F")
        url = (Sys.iswindows() ? "file:///" : "file://") * path
        install() = Installer.try_download_prebuilt(rust; base_url=url)
        triple = _target_triple()
        if triple === nothing
            @test !install()
            @test !ispath(rust)
            return
        end
        lib = Sys.iswindows() ? "amalthea.dll" :
              Sys.isapple() ? "libamalthea.dylib" : "libamalthea.so"
        dest = joinpath(rust, "target", "release", lib)

        project = joinpath(root, "Project.toml")
        manifest = joinpath(release, "SHA256SUMS.txt")
        suffix = triple * splitext(lib)[2]
        current, legacy = "libamalthea-$suffix", "libluna_rust-$suffix"
        checksum(data, name) = bytes2hex(sha256(data)) * "  $name\n"
        write(joinpath(release, legacy), "legacy")
        write(manifest, checksum("legacy", legacy))
        write(project, "version = \"1.0.0\"\n")
        @test install()
        @test read(dest, String) == "legacy"

        write(project, "version = \"1.0.1\"\n")
        write(dest, "previous")
        @test !install()
        @test read(dest, String) == "previous"

        # A corrupt preferred asset must never fall through to a valid legacy one.
        write(project, "version = \"1.0.0\"\n")
        write(manifest, checksum("legacy", legacy), checksum("current", current))
        write(joinpath(release, current), "damaged")
        @test !install()
        @test read(dest, String) == "previous"

        write(joinpath(release, current), "current")
        @test install()
        @test read(dest, String) == "current"
        write(project, "version = \"1.0.1\"\n")
        write(dest, "previous")
        @test install()
        @test read(dest, String) == "current"

        write(dest, "local")
        withenv("AMALTHEA_RUST_SKIP_DOWNLOAD" => "1") do
            @test !install()
        end
        @test read(dest, String) == "local"
        marker = joinpath(root, ".git")
        mkdir(marker)
        @test !install()
        @test read(dest, String) == "local"
        rm(marker)
        write(marker, "gitdir: ../linked-worktree\n")
        @test !install()
        @test read(dest, String) == "local"
    end

    @testset "offline release selection and checkout protection" begin
        mktempdir() do root
            deps = mkdir(joinpath(root, "deps"))
            for name in ("build.jl", "build_platforms.jl")
                cp(joinpath(@__DIR__, "..", "deps", name), joinpath(deps, name))
            end
            # Load the real installer before the crate exists so its top-level
            # build cannot run. Invoke the new module's methods in their world.
            withenv("AMALTHEA_RUST_SKIP_DOWNLOAD" => "0", "AMALTHEA_CUDA_BUILD" => "off",
                    "AMALTHEA_REQUIRE_CUDA_TESTS" => "0") do
                with_logger(NullLogger()) do
                    Base.include(Installer, joinpath(deps, "build.jl"))
                    Base.invokelatest(check_release, root)
                end
            end
        end
    end
end
