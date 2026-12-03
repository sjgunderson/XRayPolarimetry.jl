module XRayPolarimetry

import FITSFiles
import SpectralFitting as SF

export load_ixpe, ConstantPolarization, LinearPolarization, PowerLawPolarization
export build_ixpe_problem, plot_stokes

include("data.jl")
include("models.jl")
include("fit-problem.jl")
include("plotting.jl")

end
