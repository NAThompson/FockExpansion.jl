# Field values ψ_kp of the matched inner functions of ../local_energy on a few rays.
# usage: julia -t 8 --project=../matching rays.jl      → data/rays.jls
include("mapped.jl")
const RAYS = [
    (0.05, 1.1),
    (0.3, 1.1),
    (0.6, 1.1),
    (π / 4, 1.1),
    (π / 4, 3.0),
    (0.3, 0.3),
    (0.3, 3.0),
    (π / 4, 0.3),
]
const VARIANTS = [
    ("s1_L40", 128, 80),
    ("s1_L32", 128, 70),
    ("s1_L16", 128, 70),
    ("s1_L40_pert", 128, 70),
    ("s1_L40", 96, 70),
    ("s1_L40", 160, 70),
]
function build_rays()
    out = Dict{Any,Any}()
    for (tag, n, K) in VARIANTS
        d = deserialize(joinpath(cachedir(), "le_inner_$(tag)_n$(n)_K$(K).jls"))
        out[(tag, n, K)] = ray_values(SGrid(Double64, n), d, RAYS)
        println("rays ", (tag, n, K))
        flush(stdout)
    end
    serialize(joinpath(datadir(), "rays.jls"), (; rays = RAYS, vals = out))
end

abspath(PROGRAM_FILE) == @__FILE__() && build_rays()
