using Test,Random
include("../src/solve.jl")
include("../src/cost.jl")
include("../src/blockclock.jl")
@testset "Independent scenario and order enumeration" begin
    rng=Xoshiro(47471)
    for k=0:1, b=1:5, c in (0.,.125), rep=1:3
        n=5
        x=rand(rng,-4:4,n+2k)
        z=blocklp(x,k,b,c)
        g=blockgrid(x,k,b,c)
        histories=collect(Iterators.product(ntuple(_->0:2k,cld(n,b))...))
        price(q)=minimum(sum(x[t+w[cld(t,b)]]*q[t] for t=1:n) for w in histories)-c*sum(abs,diff([0;q;0]))
        @test abs(price(z.q)-z.lo)<1e-8
        @test price(g.q)==maximum(price(collect(t)) for t in Iterators.product(ntuple(_->-1:1,n)...))
        @test g.value<=z.hi+1e-7
        if b==1 || k==0
            @test abs(g.value-z.lo)<1e-7
        end
        if b==n
            @test abs(costlp(x,k,c).lo-z.lo)<1e-7
        end
    end
end
@testset "Precision and duration counterexamples" begin
    for b=2:8
        x=ones(b+2)
        x[b]=-1
        for t=b-1:-1:1
            x[t]=-2x[t+1]
        end
        @test blocklp(x,1,b,0.).lo≈1/3
        @test blockgrid(x,1,b,0.).value==0
    end
    for k=1:2
        x=[isodd(fld(t-1,7)) ? -1. : 1. for t=1-k:28+k]
        q=blockgrid(x,k,1,0.).q
        @test sum(abs,q)==4*(7-2k)
        @test turn(q)==8
    end
end
