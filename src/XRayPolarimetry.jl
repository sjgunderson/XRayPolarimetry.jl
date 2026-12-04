module XRayPolarimetry

import FITSFiles
import SpectralFitting as SF

export load_ixpe, ConstantPolarization, LinearPolarization, PowerLawPolarization
export STDisc, load_stdisc_tables
export STCone, STBowl, STTorus, load_stcone_tables, load_stbowl_tables, load_sttorus_tables
export build_ixpe_problem, ixpe_model, update_ixpe_models!, plot_stokes

include("data.jl")
include("models.jl")
include("stokes-tables.jl")
include("stdisc.jl")
include("stokes-geometries.jl")
include("fit-problem.jl")
include("plotting.jl")

end
