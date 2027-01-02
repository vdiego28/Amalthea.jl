using TestItems

@testitem "Utils" tags=[:fields] begin
    import Amalthea: Utils
    import HDF5, Dates

    @testset "dict->HDF5" begin
        mktempdir() do dir
            d = Dict{String, Any}(
                "float" => 1.0, "float[]" => [1.0, 2.0, 3.0], "string" => "foo",
                "nothing" => nothing, "bitarray" => BitArray([true, false, true]),
                "dict" => Dict("foo" => 5, "bar" => [1, 2, 3], "baz" => Dict("complex" => 5.0+2.0im)))
            path = joinpath(dir, "test.h5")
            Utils.save_dict_h5(path, d)
            @test_throws "Set force=true to overwrite" Utils.save_dict_h5(path, d; force=false)
            for k in ("float", "bitarray", "nothing")
                @test_throws "Dataset $k exists in $path. Set force=true to overwrite." Utils.save_dict_h5(path, Dict(k => d[k]))
            end

            HDF5.h5open(path) do file
                for k in ("float", "float[]", "string", "bitarray")
                    @test d[k] == read(file[k])
                end
                @test read(file["nothing"]) == Float64[]
                @test read(file["dict"]) == d["dict"]
            end
            # Nothing is represented by an empty array on disk.
            @test Utils.load_dict_h5(path) == merge(d, Dict("nothing" => Float64[]))
            before = read(path)
            change = Dict("new" => 3, "dict" => Dict("foo" => [6.5, 7.5]))
            @test_throws "Dataset dict/foo exists" Utils.save_dict_h5(path, change)
            @test_throws ArgumentError Utils.save_dict_h5(path, Dict("dict" => 1); force=true)
            aliased = Dict("dict/foo" => 2, "dict" => Dict("foo" => 3))
            @test_throws "Repeated dataset dict/foo" Utils.save_dict_h5(path, aliased; force=true)
            @test read(path) == before
            # An embedded NUL fails during conversion to HDF5 strings,
            # after checking the path but before linking the replacement.
            bad = Dict("dict/foo" => ["first", "bad\0value"])
            @test_throws ArgumentError Utils.save_dict_h5(path, bad; force=true)
            @test Utils.load_dict_h5(path) == merge(d, Dict("nothing" => Float64[]))
            Utils.save_dict_h5(path, change; force=true)
            updated = Utils.load_dict_h5(path)
            @test updated["new"] == 3
            @test updated["dict"] == merge(d["dict"], change["dict"])
            @test updated["float"] == 1.0
            delete!(d, "nothing")
            Utils.save_dict_h5(path, d; rmold=true)
            @test Utils.load_dict_h5(path) == d
            Utils.save_dict_h5(path, (; label="different"); rmold=true)
            @test Utils.load_dict_h5(path) == Dict("label" => "different")
            @test_throws "file does not exist" Utils.load_dict_h5(joinpath(dir, "absent.h5"))
        end
    end

    @testset "subscripts" begin
        for (i, ch) in zip(0:9, "₀₁₂₃₄₅₆₇₈₉")
            @test Utils.subscript(i) == Utils.subscript(string(i)) ==
                  Utils.subscript(only(string(i))) == string(ch)
            @test Utils.unsubscript(ch) == string(i)
        end
        @test Utils.subscript(123456789) == Utils.subscript("123456789") == "₁₂₃₄₅₆₇₈₉"
        @test Utils.subscript("0123456789") == "₀₁₂₃₄₅₆₇₈₉"
        @test Utils.unsubscript("₀₁₂₃₄₅₆₇₈₉") == "0123456789"
        @test Utils.subscript(-12) == "₋₁₂"
    end

    @testset "date formatting" begin
        start = Dates.DateTime(2022, 1, 1)
        cases = (
            (Dates.Millisecond(0), "0.000 seconds"),
            (Dates.Millisecond(2123), "2.123 seconds"),
            (Dates.Millisecond(59999), "59.999 seconds"),
            (Dates.Minute(1), "1 minute, 0.000 seconds"),
            (Dates.Hour(1), "1 hour, 0 minutes, 0.000 seconds"),
            (Dates.Hour(2), "2 hours, 0 minutes, 0.000 seconds"),
            (Dates.Second(4532), "1 hour, 15 minutes, 32.000 seconds"),
            (Dates.Millisecond(4532123), "1 hour, 15 minutes, 32.123 seconds"),
            (Dates.DateTime(2022, 2, 1, 0, 15, 32, 123) - start, "744 hours, 15 minutes, 32.123 seconds"),
            (Dates.Year(1), "8760 hours, 0 minutes, 0.000 seconds"),
            (Dates.Second(-4532), "-1 hour, -15 minutes, -32.000 seconds"),
        )
        @testset "$elapsed" for (elapsed, expected) in cases
            @test Utils.format_elapsed((start + elapsed) - start) == expected
        end
    end
end
