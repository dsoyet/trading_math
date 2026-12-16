using Test
module A
include("../experiments/E157.jl")
end
module B
include("../experiments/E156.jl")
end
include("../experiments/phase4_chart.jl")
# Literal FIFO queue and direct account replay
function replay(r,q,s,c=0)
    lots=Int[]
    ban=false
    price=prev=0
    for i in 1:5
        x=q[i]
        prev*x<=0 && empty!(lots)
        while length(lots)>abs(x)
            popfirst!(lots)
        end
        if abs(x)>length(lots)
            ban |= sign(x)*(price*length(lots)-sum(lots))<0
            append!(lots,fill(price,abs(x)-length(lots)))
        end
        price+=r[i+1]
        prev=x
    end
    g=typemax(Int)
    for k in 0:2
        e=m=5s
        prev=0
        for i in 1:5
            e-=c*abs(q[i]-prev)
            5e<4m && return (0,ban)
            e+=q[i]*r[i+k]
            m=max(e,m)
            5e<4m && return (0,ban)
            prev=q[i]
        end
        e-=c*abs(prev)
        5e<4m && return (0,ban)
        g=min(g,e-5s)
    end
    g,ban
end
@testset "Phase IV" begin
    paths=A.artificial()
    for (file,body) in (("results/E154.csv",A.study(paths)),("results/E156.csv",B.endpoints()),
                        ("results/E157.csv",A.restrictions()),("PHASE4_CHART.md",chart()))
        @test replace(read(joinpath(@__DIR__,"..",file),String),"\r\n"=>"\n")==body
    end
    for r in (paths[30],paths[87],[3,4,-5,4,-2,-5,1],[5,5,2,1,-2,-4,2]),c in 0:1
        v=first(A.frontier(r,c))
        for (j,s) in enumerate(A.budgets)
            best=zeros(Int,2)
            for q in Iterators.product(ntuple(_->-2:2,5)...)
                g,b=replay(r,q,s,c)
                @assert b==A.violates(q,r)
                best[1]=max(best[1],g)
                b || (best[2]=max(best[2],g))
            end
            @test best==v[:,j]
        end
    end
    @test first(A.frontier([3,4,-5,4,-2,-5,1]))[:,1:6]==[0 0 5 7 8 8;0 0 3 7 7 7]
    v=A.rules(paths[30])
    @test v[38,4]==0 && all(v[i+1,4]==1 for i in (0,5,33,36))
    @test [B.ticket(paths[87],s,t) for t in 0:2,s in A.budgets]==[10 10 12 12 12 12;4 4 4 6 6 6;0 6 12 12 12 12]
end
@testset "Independent endpoint replay" begin
    for r in A.artificial(),s in A.budgets,mode in 0:2,cap in 1:2
        best=0
        for i in 1:4,j in i+1:5,h in 1:cap
            val=typemax(Int)
            for d in 0:1
                e=m=5s
                for t in 1:6
                    held=i+(mode==1)*d<=t<=j+(mode==2)*d
                    e+=held*h*r[t+1]
                    m=max(m,e)
                    5e<4m && (val=0)
                end
                val=min(val,e-5s)
            end
            best=max(best,val)
        end
        @test best==B.ticket(r,s,mode,cap)
    end
end
