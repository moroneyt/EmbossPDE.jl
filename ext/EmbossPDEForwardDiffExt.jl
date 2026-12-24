module EmbossPDEForwardDiffExt

import EmbossPDE
using ForwardDiff: Dual, value

# Recursive, to handle the nested dual numbers used for second derivatives
EmbossPDE.primal(d::Dual) = EmbossPDE.primal(value(d))

end # module EmbossPDEForwardDiffExt
