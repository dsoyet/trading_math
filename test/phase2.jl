using Test
include("../src/data.jl")
include("../src/solve.jl")
include("../src/features.jl")
include("../src/cost.jl")
include("../src/account.jl")
include("../src/ddcert.jl")
@testset "exact witness replay" begin
    r=[1,5,-3,-4,-3,5]
    @test costlp(r,1,1/8).q≈[-1,-31/63,-1,-59/63]
    @test costlp(r,1,1/3).q≈[-9/68,1/17,-1,0]
    @test costlp([4,5,2,-1,1],1,.01).q≈[1,-1/3,1]
    p=[5.,5,-1,5,5]
    h=Rules(dd=.01)
    @test replay(p,1,[1.,.2,1],h,[0]).violation==0
    @test replay(p,1,[1.,.2,1],h,[0]).lo≈4.82
    for js in ([0],[-1,0,1])
        a=human(p,1,h;shifts=js)
        b=ddcheck(p,1,.01,js)
        @test a.lo≈b.hi atol=1e-7
        @test a.lo≈b.lo atol=1e-7
        c=ddcheck(p,1,.01,js;floorpair=(.90*b.lo,.90*b.hi+1e-6))
        @test c.lo<=c.hi+1e-8 && c.margin>=-1e-7
        @test length(js)==1 ? c.lo>2.35 : c.hi<1.58
    end
    x=[-1,-5,5,4,-5,-2,2,2]
    y=[x[end];x;x[1]]
    q=[-1,1,1,1,1,-1,1,1]
    @test spectrum(y,q)==[6,6,6]
    @test minimum(q.*(3circshift(x,-1)+x+3circshift(x,1)))==1
    @test features(y,q).gains==[1,-1,2,4]
    @test costlp(y,1,.05).q≈q
    z=[1000.;1000;1;[(-1)^(i-3) for i=3:85]]
    @test human(z,1,Rules(fee=0.)).lo≈84
    for js in ([0],[-1,0,1])
        @test human(z,1,Rules(fee=0.,no3=true);shifts=js).lo≈63
        @test human(z,1,Rules(fee=0.,rolling=true);shifts=js).lo≈21
    end
    @test human(z,1,Rules(fee=0.,feedback=.1)).status==JuMP.MOI.INFEASIBLE
end
@testset "independent DP with variable fees" begin
    rng=Xoshiro(415000)
    for n in 2:6, i=1:8
        g=randn(rng,n)
        c=rand(rng,n+1)
        exact=maximum(dot(g,collect(q))-dot(c,abs.(diff([0;collect(q);0]))) for q in Iterators.product(ntuple(_->-1:1,n)...))
        @test bounddp(g,c)≈exact atol=1e-10
    end
end
