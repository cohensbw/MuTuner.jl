using MuTuner
using Test
using Statistics

@testset "MuTuner.jl" begin
    
    # test forgetful mean and variance
    c      = 0.5
    N      = 10
    x      = rand(N)
    x̄_Ot   = 0.0
    v̄_Ot   = 0.0
    x̄_Ot²  = 0.0
    v̄_Ot²  = 0.0
    x̄s_Ot  = zeros(N)
    v̄s_Ot  = zeros(N)
    x̄s_Ot² = zeros(N)
    v̄s_Ot² = zeros(N)
    for t in 0:(N-1)
        # update forgetful mean and variance
        xs_Ot       = @view x[1:t+1]
        x̄_Ot, v̄_Ot  = update_forgetful_mv(xs_Ot, x̄_Ot, v̄_Ot, c)
        x̄s_Ot[t+1]  = x̄_Ot
        v̄s_Ot[t+1]  = v̄_Ot
        # calculate forgetful mean and variance from scratch
        xs_Ot²      = @view x[ceil(Int,c*t)+1:t+1]
        x̄_Ot²       = mean(xs_Ot²)
        v̄_Ot²       = var(xs_Ot², corrected=false)
        x̄s_Ot²[t+1] = x̄_Ot²
        v̄s_Ot²[t+1] = v̄_Ot²
    end
    # test that forgetful mean is calculated correctly
    @test all(x̄s_Ot .≈ x̄s_Ot²)
    # test that forgetful variance is calculated correctly
    @test all(v̄s_Ot .≈ v̄s_Ot²)

    # test replay and save with both real and complex signs
    for complex_sign_problem in (false, true)
        μtuner = init_mutunerlogger(
            target_density = 0.5,
            inverse_temperature = 4.0,
            system_size = 16,
            complex_sign_problem = complex_sign_problem
        )
        for i in 1:20
            s = complex_sign_problem ? cis(0.1*i) : 1.0
            update!(μtuner, 0.5 + 0.01*i, 70.0, s)
        end
        state = [getfield(μtuner, f) for f in fieldnames(typeof(μtuner))]
        # replay must succeed and end at the logger's current state
        r = replay(μtuner)
        @test r.N_bar_traj[end] == μtuner.N_bar
        @test r.N²_bar_traj[end] == μtuner.N²_bar
        @test r.κ_bar_traj[end] == μtuner.κ_bar
        # replay must not mutate the logger
        @test state == [getfield(μtuner, f) for f in fieldnames(typeof(μtuner))]
        # save must succeed and not mutate the logger
        save(μtuner, "mutuner.csv", mktempdir())
        @test state == [getfield(μtuner, f) for f in fieldnames(typeof(μtuner))]
    end

    # test that save keeps small values and validates value_format
    μtuner = init_mutunerlogger(
        target_density = 0.5,
        inverse_temperature = 4.0,
        system_size = 16
    )
    for i in 1:50
        update!(μtuner, 0.5 + 1e-4*sin(i), 64.0, 1.0)
    end
    @test 0 < μtuner.μ_var < 1e-6 # small enough to be lost with the old "%.6f" format
    dir = mktempdir()
    save(μtuner, "mutuner.csv", dir)
    lines = readlines(joinpath(dir, "mutuner.csv"))
    header = split(lines[1])
    row = split(lines[end])
    @test length(row) == length(header)
    μ_var_saved = parse(Float64, row[findfirst(==("mu_var"), header)])
    @test isapprox(μ_var_saved, μtuner.μ_var, rtol = 1e-4)
    # an invalid value_format throws before any file is created
    @test_throws ArgumentError save(μtuner, "bad.csv", dir; value_format = "%.4e %.4e")
    @test !isfile(joinpath(dir, "bad.csv"))

    # test that save uses the requested delimiter for the header and every row
    for delimiter in (',', '\t', ";", " % ")
        save(μtuner, "delim.csv", dir; delimiter = delimiter)
        lines = readlines(joinpath(dir, "delim.csv"))
        header = split(lines[1], delimiter)
        @test header[1] == "t" && header[end] == "sign_var_imag"
        @test all(length(split(line, delimiter)) == length(header) for line in lines)
        μ_var_saved = parse(Float64, split(lines[end], delimiter)[findfirst(==("mu_var"), header)])
        @test isapprox(μ_var_saved, μtuner.μ_var, rtol = 1e-4)
    end
    # an empty delimiter throws before any file is created
    @test_throws ArgumentError save(μtuner, "bad.csv", dir; delimiter = "")
    @test !isfile(joinpath(dir, "bad.csv"))

    # test that init_mutunerlogger works with Float32 and promotes mixed types
    μtuner = init_mutunerlogger(target_density = 0.5f0, inverse_temperature = 4f0, system_size = 16)
    @test μtuner isa MuTunerLogger{Float32, Float32}
    update!(μtuner, 0.5f0, 64f0, 1f0)
    @test μtuner.μ_tp1 isa Float32
    μtuner = init_mutunerlogger(target_density = 0.5f0, inverse_temperature = 4f0, system_size = 16,
                                complex_sign_problem = true)
    @test μtuner isa MuTunerLogger{Float32, ComplexF32}
    μtuner = init_mutunerlogger(target_density = 0.5f0, inverse_temperature = 4.0, system_size = 16)
    @test μtuner isa MuTunerLogger{Float64, Float64}

    # test that the positional and keyword constructors work with Float32 defaults
    @test MuTunerLogger(0.5f0, 4f0, 16) isa MuTunerLogger{Float32, Float32}
    @test MuTunerLogger(n₀ = 0.5f0, β = 4f0, V = 16) isa MuTunerLogger{Float32, Float32}

    # test that update! converts the sign to the logger's sign type
    μtuner = init_mutunerlogger(target_density = 0.5, inverse_temperature = 4.0, system_size = 16)
    update!(μtuner, 0.5, 64.0, 1)
    update!(μtuner, 0.5, 64.0, -1)
    @test μtuner.s_traj == [1.0, -1.0]
    μtuner = init_mutunerlogger(target_density = 0.5, inverse_temperature = 4.0, system_size = 16,
                                complex_sign_problem = true)
    update!(μtuner, 0.5, 64.0, 1.0)
    update!(μtuner = μtuner, n = 0.5, N² = 64.0)
    @test μtuner.s_traj == [1.0 + 0.0im, 1.0 + 0.0im]

    # test that a failed update! leaves the logger unchanged
    μtuner = init_mutunerlogger(target_density = 0.5, inverse_temperature = 4.0, system_size = 16)
    update!(μtuner, 0.5, 64.0, 1.0)
    @test_throws InexactError update!(μtuner, 0.5, 64.0, cis(0.3))
    @test_throws InexactError update!(μtuner, 0.5 + 0.1im, 64.0, 1.0)
    @test length(μtuner.μ_traj) == length(μtuner.s_traj) == length(μtuner.N_traj) == length(μtuner.N²_traj) == 1

end
# save_hdf5 is only available once HDF5 is loaded
@testset "save_hdf5 without HDF5" begin
    μtuner = init_mutunerlogger(target_density = 0.5, inverse_temperature = 4.0, system_size = 16)
    update!(μtuner, 0.5, 64.0, 1.0)
    err = try save_hdf5(μtuner, "x.h5", mktempdir()); nothing catch e; e end
    @test err isa MethodError
    @test occursin("using HDF5", sprint(showerror, err))
end

using HDF5

@testset "save_hdf5" begin
    for complex_sign_problem in (false, true)
        μtuner = init_mutunerlogger(
            target_density = 0.5,
            inverse_temperature = 4.0,
            system_size = 16,
            complex_sign_problem = complex_sign_problem
        )
        for i in 1:20
            s = complex_sign_problem ? cis(0.1*i) : 1.0
            update!(μtuner, 0.5 + 0.01*i, 70.0, s)
        end
        state = [getfield(μtuner, f) for f in fieldnames(typeof(μtuner))]
        r = replay(μtuner)
        dir = mktempdir()
        save_hdf5(μtuner, "mutuner.h5", dir)
        # saving must not modify the logger
        @test state == [getfield(μtuner, f) for f in fieldnames(typeof(μtuner))]
        h5open(joinpath(dir, "mutuner.h5"), "r") do fin
            @test read(fin["parameters/n0"]) == μtuner.n₀
            @test read(fin["parameters/V"]) == μtuner.V
            @test read(fin["parameters/c"]) == μtuner.c
            @test read(fin["state/mu_next"]) == μtuner.μ_tp1
            @test read(fin["timeseries/t"]) == 0:19
            # values are stored exactly, including complex values
            @test read(fin["timeseries/mu"]) == r.μ_traj
            @test read(fin["timeseries/N"]) == r.N_traj
            @test read(fin["timeseries/sign"]) == r.s_traj
            @test read(fin["timeseries/mu_var"]) == r.μ_var_traj
            @test read(fin["timeseries/N_bar"]) == r.N_bar_traj
            @test read(fin["timeseries/kappa_bar"]) == r.κ_bar_traj
            @test read(fin["timeseries/sign_var"]) == r.s_var_traj
        end
    end
end
