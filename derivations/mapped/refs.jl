# Reference values of Ψ on the rays of rays.jl: Hylleraas functions (504 and 322 terms, own
# normalisation) and the close-coupling outer function of ../local_energy (l ≤ 40; near zone
# 3 ≤ ρ ≤ 8 on its grid, far zone beyond, interpolated in ρ between far grid points;
# normalised like the Fock functions, ψ₀₀ = 1).
# usage: julia --project=../matching refs.jl      → data/refs.jls
include("mapped.jl")
include("rays.jl")
include(joinpath(@__DIR__, "..", "local_energy", "le.jl"))
const RHOS = sort(unique(vcat(0.25:0.25:8, [9.0, 10, 12, 14, 16, 18, 20, 24, 28])))
function build_refs()
    h = hyl_fn(12)
    h10 = hyl_fn(10)
    of = deserialize(joinpath(@__DIR__, "..", "local_energy", "data", "outer_s1_L40.jls"))
    hv = zeros(length(RAYS), length(RHOS))
    hv10 = zeros(length(RAYS), length(RHOS))
    ov = fill(NaN, length(RAYS), length(RHOS))
    oρ = fill(NaN, length(RHOS))
    for (j, ρ) in enumerate(RHOS), (i, (φ, θ)) in enumerate(RAYS)
        hv[i, j] = Float64(hyl_polar(h, ρ, φ, θ).Ψ)
        hv10[i, j] = Float64(hyl_polar(h10, ρ, φ, θ).Ψ)
        ρ < 3 && continue
        x = cos(θ)
        near = ρ <= of.gA[end]
        grid = near ? of.gA : of.gB
        row =
            near ? surfrow(of.LA, of.NA, HSCC.gbasis(of.NA, φ)[1], φ, x) :
            surfrow(of.LB, of.NB, mbasis2(of.NB, of.σ, φ)[1], φ, x)
        f(q) = grid[q]^-2.5 * dot(row, near ? of.FA[q] : of.FB[q])
        q = argmin(abs.(grid .- ρ))
        if abs(grid[q] - ρ) < 1e-9
            ov[i, j] = f(q)
        else
            # between grid points: linear interpolation of log Ψ in ρ
            q = findlast(<=(ρ), grid)
            a, b = grid[q], grid[q+1]
            fa, fb = f(q), f(q + 1)
            t = (ρ - a) / (b - a)
            ov[i, j] =
                fa * fb > 0 ? sign(fa) * exp((1 - t) * log(abs(fa)) + t * log(abs(fb))) :
                (1 - t) * fa + t * fb
        end
        oρ[j] = grid[q]
    end
    println(
        "far grid: ",
        of.gB[1:min(end, 12)],
        " … ",
        of.gB[end],
        "  near: ",
        of.gA[1],
        " … ",
        of.gA[end],
    )
    serialize(
        joinpath(datadir(), "refs.jls"),
        (;
            rays = RAYS,
            ρs = RHOS,
            hyl = hv,
            hyl10 = hv10,
            outer = ov,
            oρ,
            Ehyl = Float64(h.E),
        ),
    )
end
abspath(PROGRAM_FILE) == @__FILE__() && build_refs()
