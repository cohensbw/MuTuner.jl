module MuTunerHDF5Ext

using MuTuner
using HDF5

function MuTuner.save_hdf5(μtuner::MuTunerLogger, filename::String, filepath::String = "")

    # replay the tuner to get the time series of all quantities
    r = replay(μtuner)

    h5open(joinpath(filepath, filename), "w") do fout

        # tuner parameters
        parameters = create_group(fout, "parameters")
        parameters["n0"]    = μtuner.n₀
        parameters["N0"]    = μtuner.N₀
        parameters["beta"]  = μtuner.β
        parameters["V"]     = μtuner.V
        parameters["u0"]    = μtuner.u₀
        parameters["alpha"] = μtuner.α
        parameters["c"]     = μtuner.c

        # current state needed to continue tuning
        state = create_group(fout, "state")
        state["mu_next"] = μtuner.μ_tp1

        # time series, one entry per time step
        timeseries = create_group(fout, "timeseries")
        timeseries["t"]          = collect(0:length(r.μ_traj)-1)
        timeseries["mu"]         = r.μ_traj
        timeseries["N"]          = r.N_traj
        timeseries["Nsqrd"]      = r.N²_traj
        timeseries["sign"]       = r.s_traj
        timeseries["mu_bar"]     = r.μ_bar_traj
        timeseries["mu_var"]     = r.μ_var_traj
        timeseries["N_bar"]      = r.N_bar_traj
        timeseries["N_var"]      = r.N_var_traj
        timeseries["Nsqrd_bar"]  = r.N²_bar_traj
        timeseries["kappa_bar"]  = r.κ_bar_traj
        timeseries["kappa_fluc"] = r.κ_fluc_traj
        timeseries["kappa_min"]  = r.κ_min_traj
        timeseries["kappa_max"]  = r.κ_max_traj
        timeseries["sign_bar"]   = r.s_bar_traj
        timeseries["sign_var"]   = r.s_var_traj
    end

    return nothing
end

end
