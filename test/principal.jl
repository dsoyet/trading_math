using Test
module S158
include("../experiments/summary158.jl")
end
module S159
include("../experiments/E159.jl")
end
module OldTicket
include("../experiments/E156.jl")
end
using .S158: pair158, artificial, states158, specs158, cuts158, budgets, endpoint158
read158(file)=replace(read(joinpath(@__DIR__,"..",file),String),"\r\n"=>"\n")
# No pressure transform. Apply cash flows directly, compare equity to both floors.
function replay158(r,spec,state)
    c,h,K=spec
    C,E,M=state
    best=zeros(Int,2)
    losses=fill(1//1,2,51)
    for q in Iterators.product(ntuple(_->-2:h:2,5)...)
        dd=0//1
        g=typemax(Int)
        low=E
        for d in -K:K
            prev=0
            e,m=E,M
            for i in 1:6
                now=i==6 ? 0 : q[i]
                e-=c*abs(now-prev)
                low=min(low,e)
                dd=max(dd,(m-e)//m)
                if i<=5
                    e+=now*r[i+1+d]
                    m=max(m,e)
                    low=min(low,e)
                    dd=max(dd,(m-e)//m)
                end
                prev=now
            end
            g=min(g,e-E)
        end
        g<0 && continue
        for z in 1:2
            (z==1 ? dd<=1//5 : low>=4*C÷5) || continue
            best[z]=max(best[z],g)
            losses[z,g+1]=min(losses[z,g+1],dd)
        end
    end
    best,[minimum(losses[z,1+cld(best[z]*t,100):end]) for t in cuts158,z in 1:2]
end
@testset "Principal vs peak" begin
    csv=S158.output158()
    @test read158("results/E158.csv")==csv
    @test read158("results/E159.csv")==S159.output159()
    @test read158("PHASE4_COMPARISON.md")==S158.summary158(csv)
    R=artificial()
    @test S158.study(R)==read158("results/E154.csv")
    @test OldTicket.endpoints()==read158("results/E156.csv")
    @test S158.restrictions()==read158("results/E157.csv")
    for (i,r) in enumerate(R)
        a=pair158(r)
        old=S158.rules(r)
        for (j,s) in enumerate(budgets)
            @test [endpoint158(r,5s,5s,5s,m,h)[1] for m in 0:2,h in 1:2]==
                [OldTicket.ticket(r,s,m,h) for m in 0:2,h in 1:2]
            @test a.v[2:12,1,j]==[old[1+(1<<k),j] for k in 0:10]
        end
        for spec in specs158
            v=spec==first(specs158) ? a.v : pair158(r,spec).v
            f=first(S158.frontier(r,spec...))
            @test v[[1,7],1,1:12]==f[:,1:12]
            @test all(v[:,1,:].<=v[:,2,:])
            if i in (4,31,123)
                for j in (1,7,13,17)
                    best,dd=replay158(r,spec,states158[j])
                    @test best==v[1,:,j]
                    spec==first(specs158) && @test dd==a.risk[:,:,j]
                end
            end
        end
        for (k,x) in enumerate(S159.thresholds158(r))
            @test x.xP>=5*x.xB
            @test x.U==a.U
            for (j,(C,E,M)) in enumerate(states158)
                @test (a.risk[k,2,j]>1//5)==(100*a.v[1,1,j]<x.t*a.v[1,2,j])
                C==5 && (M==40 || E==M) || continue
                for z in 1:2
                    met=100*a.v[1,z,j]>=x.t*a.U
                    @test met==(E==M ? E-5>=(z==1 ? x.xP : x.xB) : E>=(z==1 ? x.floorP : x.floorB))
                end
            end
        end
    end
    @test pair158([3,4,-5,4,-2,-5,1]).v[[1,7],2,1:6]==[0 0 5 8 8 8;0 0 4 7 7 7]
end
@testset "Independent release boundaries and witnesses" begin
    R=artificial()
    for (i,r) in enumerate(R)
        a=pair158(r)
        # State 7 has M=10, outside the fixed M=40 experiment.
        if i<=16
            b,dd=replay158(r,first(specs158),states158[7])
            @test b==a.v[1,:,7] && dd==a.risk[:,:,7]
        end
        x=first(S159.thresholds158(r))
        @test x.xB==0 || 5*x.xB<=x.xP
        @test max(0,x.floorB-5)==x.xB
    end
    @test [endpoint158(R[87],5,5,5,t,2) for t in 0:2]==[(10,12),(4,4),(0,12)]
    @test pair158(R[31]).v[[1,7],:,1]==[16 16;14 16]
    @test pair158(R[123]).v[[1,7],:,1]==[1 9;1 7]
    @test pair158(R[4]).risk[:,2,1]==fill(5//12,3)
    @test S158.profile((-1,-2,1,2,2),R[123],0,1).g==9
    @test S158.violates((-1,-2,1,2,2),R[123])
    @test S158.draw158((1,-2,-1,1,2),R[4],5,5)==5//12
    @test S158.profile((1,-2,-1,1,2),R[4],0,1).g==12
    @test S158.profile((0,-2,0,0,2),R[4],0,1).g==4
end
@testset "Report aggregates" begin
    R=artificial()
    A=pair158.(R)
    @test [sum(x.v[1,z,j] for x in A) for j in (1,13,14,15,16,17),z in 1:2]==
        [1976 2283;2358 2947;2759 2982;2956 2982;2848 2982;1957 2982]
    @test count(x->x.v[1,1,15]==x.U>x.v[1,1,17],A)==167
    rows=filter(x->x[1].U>0,S159.thresholds158.(R))
    @test length(rows)==255
    for (j,n) in enumerate((209,209,208))
        @test count(x->x[j].xP>x[j].xB,rows)==n
        @test sort([x[j].xP for x in rows])[[128,230,255]]==[14,35,47]
        @test sort([x[j].xB for x in rows])[[128,230,255]]==[1,5,9]
    end
    @test maximum(x[1].floorB for x in rows)==14
    for (key,n,m) in ((:xP,4,16),(:xB,3,3))
        widths=[x[1][key]-x[3][key] for x in rows]
        @test count(>(0),widths)==n && maximum(widths)==m
    end
end
