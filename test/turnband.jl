using Test,Random
include("../src/solve.jl")
include("../src/cost.jl")
include("../src/turnband.jl")
@testset "signed turnover bounds" begin
    rng=Xoshiro(272727)
    for i=1:32
        x=randn(rng,5)
        h=robust(x,1)
        h.lower>1e-6 || continue
        f=.9h.lower
        A=[Matrix{Float64}(I,3,3);-Matrix{Float64}(I,3,3);-[x[t+j-1] for t=1:3,j=1:3]]
        b=[ones(6);fill(-f,3)]
        top=0.
        for j=1:7,k=j+1:8,l=k+1:9
            ids=[j,k,l]
            abs(det(A[ids,:]))>1e-10 || continue
            q=A[ids,:]\b[ids]
            all(A*q.<=b.+1e-8) && (top=max(top,turn(q)/3))
        end
        z=column_band(x,1,h,.9,1)
        @test z.lower-1e-7<=top<=z.upper+1e-7
        a=column_band(x,1,h,.9,-1)
        v=costlp(x,1,0.;mode=:mintv,floorval=f).lo/3
        @test a.lower-1e-7<=v<=a.upper+1e-7
        @test a.gap<1e-4
    end
end
