# Rank-revealing sparse QR (SuiteSparseQR) solvability test:  min |A x - b|  for the exported word-space systems.
# usage: julia spqr_solve.jl prefix     (files prefix.I, .J, .V (COO, 0-based), prefix.meta: nrow ncol nrhs names...)
using SparseArrays, LinearAlgebra, Printf
function main(prefix)
    meta = split(read(prefix * ".meta", String))
    nrow, ncol, nrhs = parse.(Int, meta[1:3]); names = meta[4:end]
    I = reinterpret(Int64, read(prefix * ".I")) .+ 1; J = reinterpret(Int64, read(prefix * ".J")) .+ 1; V = reinterpret(Float64, read(prefix * ".V"))
    M = sparse(I, J, V, nrow, ncol + nrhs)
    A = M[:, 1:ncol]
    sc = [1 / max(norm(A[:, j]), 1e-300) for j = 1:ncol]
    A = A * Diagonal(sc)
    t = @elapsed F = qr(A; tol = 1e-9)
    @printf("rows %d cols %d nnz %d  rank %d  nullity %d  (qr %.1fs)\n", nrow, ncol, nnz(A), rank(F), ncol - rank(F), t)
    for k = 1:nrhs
        b = Vector(M[:, ncol+k])
        x = F \ b
        @printf("  %-8s rel resid %.3e\n", names[k], norm(A * x - b) / norm(b))
    end
end
main(ARGS[1])
