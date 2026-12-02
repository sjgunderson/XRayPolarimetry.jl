module XRayPolarimetry

import FITSFiles
import SpectralFitting as SF

export load_ixpe, ConstantPolarization, LinearPolarization, PowerLawPolarization
export plot_stokes

include("data.jl")
include("models.jl")
include("plotting.jl")

end
