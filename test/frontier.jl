using Test
include("../experiments/E078.jl")
include("../src/ticketfrontier.jl")
function all83(x,kind)
    n=length(x)-2
    prices=cumsum([200-x[1];x])
    plans=NTuple{3,Int}[]
    records=NTuple{5,Int}[]
    shifts=kind==:joint ? [(u,u) for u=-1:1] : [(u,v) for u=-1:1 for v=-1:1]
    function visit(a)
        flags=127
        lo=typemax(Int)
        dd=0
        for scenario in Iterators.product(fill(shifts,length(plans))...)
            e=peak=50
            last=-10
            for ((s,t,q),(u,v)) in zip(plans,scenario)
                i=s+u
                j=t+v
                i-last>=2 || (flags &= ~16)
                last=j
                j-i>=4 || (flags &= ~32)
                j-i<=9 || (flags &= ~64)
                for k=i:j+1
                    e+=k==i || k>j ? -1 : 2q*x[k+1]
                    peak=max(e,peak)
                    dd=max(dd,peak-e)
                    if k<=j
                        e>=47 || (flags &= ~1)
                        e*200>=47prices[k+2] || (flags &= ~2)
                    end
                    peak-e<=5 || (flags &= ~4)
                    10e>=9peak || (flags &= ~8)
                end
            end
            lo=min(lo,e-50)
        end
        push!(records,(flags,lo,length(plans),sum(t->t[2]-t[1],plans;init=0),dd))
        for s=a:n-3,t=s+3:n,q in (-1,1)
            push!(plans,(s,t,q))
            visit(t+2)
            pop!(plans)
        end
    end
    visit(0)
    ts=edges83(x,kind)
    for g=0:1,H=0:3,L=0:2,D=0:2
        mask=L+4D+16g+32H
        rec=filter(t->t[1]&mask==mask,records)
        V=maximum(t->t[2],rec)
        net=setup83(ts,kind,g,H)
        z,traded,_=best83(net,L,D)
        @test (z,traded)==(V,length(rec)>1)
        near=filter(t->20t[2]>=19V,rec)
        val=Range83(length(near),extrema(t->t[3],near)...,extrema(t->t[4],near)...,extrema(t->t[5],near)...)
        @test near83(net,L,D,V)==val
    end
end
@testset "account states and near-optimal counts" begin
    for i=1:2,side in (-1,1),kind in (:joint,:independent)
        all83(d050(i,side),kind)
    end
end
