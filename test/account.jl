using Test,Random,Statistics
include("../src/solve.jl")
include("../src/cost.jl")
include("../src/account.jl")
@testset "H1 event order" begin
    h=Rules(fee=.5,capital=10.,month=1)
    a=account([2,-1,3],[1.,1.,-1.],h)
    @test a.E==[10,11.5,10.5,6.]
    @test a.dd≈1-6/11.5
    @test a.months==[1.5,-1,-4.5]
    @test a.streak==2 && a.under==2 && a.no3error==0 && a.minrolling<0
    @test a.lev≈100/6.5
    b=account([5,-1,-1,1,-1],[1.,1.,1.,1.,1.],Rules(fee=0.))
    @test b.streak==2 && b.under==4
end
@testset "H1 versus discrete enumeration" begin
    rng=Xoshiro(103456)
    for rep=1:4
        r=rand(rng,-4:4,8)
        for opts in ((;dd=.1),(;dd=.2,hold=2),(;streak=1),(;underwater=2),
                     (;leverage=4.),(;rolling=true),(;no3=true),(;feedback=.1),
                     (;entries=2,active=4),(;cap=.5,hold=2,dd=.05,no3=true))
            h=Rules(;discrete=true,month=2,fee=.125,opts...)
            shifts=rep==1 ? [0] : rep==2 ? [0,1] : [-1,0,1]
            a=human(r,1,h;shifts)
            best=-Inf
            for q in Iterators.product(ntuple(_->-1:1,6)...)
                b=replay(r,1,h.cap.*collect(q),h,shifts)
                b.violation<=1e-8 && (best=max(best,b.lo))
            end
            @test a.lo≈best atol=1e-7
            @test a.hi≈best atol=1e-7
        end
        z=human(r,1,Rules())
        @test z.lo≈costlp(r,1,.05).lo atol=1e-7
        for h in (Rules(dd=.1),Rules(dd=.1,feedback=.1,month=2),Rules(streak=2),Rules(underwater=3))
            a=human(r,1,h;shifts=[0])
            b=human(r,1,h)
            @test a.hi+1e-7>=b.lo
            @test b.lo==-Inf || b.violation<=1e-7
        end
    end
end
