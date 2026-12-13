using Test,Random
include("../src/solve.jl")
include("../src/cost.jl")
include("../src/account.jl")
include("../src/principles.jl")
@testset "principle complements" begin
    for i=1:4
        x=rand(Xoshiro(290000+i),-3:3,9)
        h=Rules(discrete=true,cap=i==2 ? .5 : 1.,hold=i==3 ? 2 : 1,dd=i==1 ? .25 : Inf,fee=.125)
        opt=fill(-Inf,6,2)
        for p in Iterators.product(ntuple(_->-1:1,7)...)
            q=collect(p).*h.cap
            z=replay(x,1,q,h,-1:1)
            z.violation>1e-7 && continue
            for (j,rule) in enumerate(principles)
                s=1+observed(x[1:8],q,rule)
                opt[j,s]=max(opt[j,s],z.lo)
            end
        end
        for (j,rule) in enumerate(principles), yes in (true,false)
            a=human(x,1,h;restriction=covering(x[1:8],h,rule,yes))
            @test a.lo≈opt[j,1+yes] atol=1e-6
            @test a.hi≈opt[j,1+yes] atol=1e-6
            @test isnothing(a.q) || observed(x[1:8],a.q,rule)==yes
        end
    end
end
