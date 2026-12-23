module EmbossPDEForwardDiffExt

import EmbossPDE
using ForwardDiff: Dual, value

# Recursive, to handle the nested dual numbers used for second derivatives
EmbossPDE.primal(d::Dual) = EmbossPDE.primal(value(d))

EmbossPDE.extended_precision(d::Dual) = one(EmbossPDE.extended_precision(value(d))) * d

end # module EmbossPDEForwardDiffExt
