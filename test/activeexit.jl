using Test
include("../experiments/E038.jl")
@testset "exit activation, inactivity and breach" begin
    for i=1:4
        r=rand(Xoshiro(380000+i),-3:3,9)
        h=Rules(discrete=true,cap=i==2 ? .5 : 1.,hold=i==3 ? 2 : 1,dd=i==1 ? .25 : Inf,fee=.125)
        for B in (1.5,3.)
            x=r[2:8]
            values38=fill(-Inf,2)
            for p in Iterators.product(ntuple(_->-1:1,7)...)
                q=collect(p).*h.cap
                z=replay(r,1,q,h,-1:1)
                z.violation>1e-7 && continue
                k=verifyexit(x,q,B)
                k<0 && continue
                a=1+(k>0)
                values38[a]=max(values38[a],z.lo)
            end
            for active in (true,false)
                a=human(r,1,h;restriction=activeexit(x,h,B,active))
                @test a.lo≈values38[1+active] atol=1e-6
                @test a.hi≈values38[1+active] atol=1e-6
            end
        end
    end
end
