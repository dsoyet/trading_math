using Test,Random
include("../src/solve.jl")
include("../src/cost.jl")
include("../src/tilt.jl")
@testset "log M and finite counting bounds" begin
    for u in (0.,.001,.002,.1,1.,20.,-5.,-1000.),grid in (false,true)
        z,m,v=cumul3(u,grid)
        t=BigFloat(u)
        if grid
            w=exp.([-t,zero(t),t])
            a=log(sum(w)/3)
            b=(w[3]-w[1])/sum(w)
            c=(w[1]+w[3])/sum(w)-b^2
        elseif u==0
            a,b,c=0,0,1/3
        else
            a,b,c=log(sinh(t)/t),coth(t)-1/t,1/t^2-1/sinh(t)^2
        end
        @test abs(z-a)<1e-11 && abs(m-b)<1e-10 && abs(v-c)<1e-8
    end
    rng=Xoshiro(46129)
    for i=1:15
        x=randn(rng,11)
        h=robust(x,1)
        A=[x[t+j-1] for t=1:9,j=1:3]
        for a in (.1,.5,.9)
            f=a*h.lower
            n=count(q->minimum(spectrum(x,collect(q)))>=f,Iterators.product(ntuple(_->-1:1,9)...))
            e=prob3(A,f,f,h,true,9)
            @test e.rateLo-1e-9<=-log(n/3^9)/9<=e.rateHi+1e-9
        end
    end
end
