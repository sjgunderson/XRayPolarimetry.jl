module XRayPolarimetry

import SpectralFitting as SF

export load_ixpe, ConstantPolarization, LinearPolarization, PowerLawPolarization

include("data.jl")
include("models.jl")

end
