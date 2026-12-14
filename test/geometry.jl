using Test,Random
include("../src/solve.jl")
include("../src/cost.jl")
include("../src/geometry.jl")
@testset "T49 vertex and corner audit" begin
    rng=Xoshiro(450007)
    for rep=1:40
        x=randn(rng,5)
        h=robust(x,1)
        A=[x[t+j-1] for t=1:3,j=1:3]
        if h.lower<1e-5
            continue
        end
        v=geom_pair(A,h,.95)
        D=[I(3);-I(3);-A']
        b=[ones(6);fill(-.95h.lower,3)]
        pts=Vector{Float64}[]
        for i=1:7,j=i+1:8,k=j+1:9
            J=[i,j,k]
            abs(det(D[J,:]))>1e-9 || continue
            q=D[J,:]\b[J]
            all(D*q .<= b.+1e-8) && push!(pts,q)
        end
        diam=maximum(mean(abs.(y-z)) for y in pts,z in pts)
        @test v.dl-1e-7<=diam<=v.du+1e-7
        @test v.a.lower-1e-7<=maximum(mean,pts)<=v.a.upper+1e-7
        @test -v.b.upper-1e-7<=minimum(mean,pts)<=-v.b.lower+1e-7
        for s in Iterators.product(ntuple(_->(-1,1),3)...)
            q=(1-v.radiusL)*h.q+v.radiusL*collect(s)
            @test maximum(abs,q)<=1+1e-12 && minimum(spectrum(x,q))>=.95h.lower-1e-8
        end
    end
end
