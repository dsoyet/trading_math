using Test,Random,Statistics
include("../src/solve.jl")
include("../src/features.jl")
include("../src/cost.jl")
@testset "C1, F" begin
    rng=Xoshiro(260613)
    for n in 2:7, rep=1:3
        r=rand(rng,-4:4,n+2)
        paths=collect.(vec(collect(Iterators.product(ntuple(_->-1:1,n)...))))
        x=r[2:end-1]
        old=Inf
        for c in (0.,.25,1.,5.)
            dp=pathdp(x,c)
            @test dp.v==maximum(q->dot(q,x)-c*turn(q),paths)
            @test costlp(x,0,c).lo≈dp.v atol=1e-7
            a=costlp(r,1,c)
            @test a.lo+1e-7>=maximum(q->minimum(spectrum(r,q))-c*turn(q),paths)
            @test turn(a.q)<=old+1e-7
            old=turn(a.q)
            @test a.gap<1e-7
            if c==0
                @test a.lo≈robust(r,1).v atol=1e-7
            end
            for mode in (:mintv,:long,:short)
                f=costlp(r,1,c;mode,floorval=.95*max(0,a.lo))
                @test minimum(spectrum(r,f.q))-c*turn(f.q)>=.95*a.lo-1e-7
                @test f.gap<1e-7
            end
        end
        p=[0;cumsum(x)]
        @test costlp(x,0,0;mode=:stop).lo≈(maximum(p)-minimum(p))/2 atol=1e-7
        h=costlp(r,1,0;mode=:stop)
        @test abs(costlp(r,1,h.hi).lo)<1e-7
        @test h.lo<=1e-7 || costlp(r,1,h.lo/2).lo>0
    end
    @test costlp([2,-1,1,1],1,0;mode=:stop).lo≈1/6
end
