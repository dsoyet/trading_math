using Test
include("../experiments/E195.jl")
include("../experiments/E198.jl")

# Directly carry every possible execution history with its own realized peak.
function brute192(c)
    function branch(t,signs,q,states)
        mass=sum(weight187(6,n,0,false) for n in 0:63 if n%(1<<t)==signs)
        stop=t==c.h || c.style==:open || (c.style==:choose && t==3)
        best=stop ? mass*all(x->x[1]>=224+c.cost*max(t-3,0),states) : -1
        t==c.h && return best
        for a in 2:2:(c.add ? 8 : q)
            total=0
            for s in (-1,1)
                next=Tuple{Int,Int}[]
                for (equity,peak) in states,delay in 0:c.k
                    e,m=equity,peak
                    for r in 0:4
                        if r==delay
                            e-=2max(0,a-q)
                            (c.pct ? 200e<(200-c.b)*m : m-e>c.b) && break
                        end
                        if r==4
                            push!(next,(e,m))
                        else
                            e+=s*(r<delay ? q : a)
                            m=max(m,e)
                            (c.pct ? 200e<(200-c.b)*m : m-e>c.b) && break
                        end
                    end
                end
                if length(next)!=(1+c.k)*length(states)
                    total=-1
                    break
                end
                v=branch(t+1,signs+((s==1)<<t),a,unique(next))
                if v<0
                    total=-1
                    break
                end
                total+=v
            end
            best=max(best,total)
        end
        best
    end
    branch(0,0,2,[(196-2c.d,200)])
end

@testset "Compensation" begin
    generated=(evidence192()...,evidence195(),evidence196(),evidence197(),evidence198(),evidence199(),evidence200())
    files=("E192.csv","E193.csv","E194.csv","E195.csv","E196.csv","E197.csv","E198.csv","E199.csv","E200.csv")
    for (f,v) in zip(files,generated)
        @test read(joinpath(@__DIR__,"../results",f),String)==v
    end
    for pct in (true,false), k in 0:1,style in (:lock,:open,:choose)
        c=Case192(;h=4,d=4,b=44,k,pct,style,cost=2)
        @test brute192(c)==solve192(c).obj
    end
    for pct in (false,true),d in (4,8)
        c=Case192(;d,pct)
        @test brute192(c)==solve192(c).obj
    end
    prev=Dict{NTuple{3,Int},Int}()
    for line in split(chomp(generated[1]),'\n')[2:end]
        d,p,k,l,r,f,g,u,v,cross=parse.(Int,split(line,','))
        @test l==get(prev,(d,p,k),max(16,4+2d)-1)+1
        prev[d,p,k]=r
        @test f<=min(g,u)<=max(g,u)<=v && cross==v-u-g+f
        for b in (l,r)
            @test corners192(b,d,p==1,k,heap192(distribution192()))==(f,g,u,v)
        end
    end
    @test length(prev)==16 && all(==(80),values(prev))
    for d in 0:4:12,pct in (false,true),k in 0:1,h in 1:6,add in (false,true)
        b=findfirst(i->1<=first199(d,i,pct,k,add)<=h,1:200)
        for budget in (isnothing(b) ? (200,) : (b-1,b))
            v=solve192(Case192(;h,d,pct,k,add,b=budget))
            @test (v.obj>0)==(!isnothing(b) && budget>=b)
        end
    end
    for k in 0:1,kind in (:wrong,:early,:late,:large,:small),rule in (:free,:two)
        scale,lines,m=envelope195(kind,k,4,6,rule)
        for i in 2:length(lines)
            x,y=lines[i-1],lines[i]
            a=x[1]-y[1]
            b=y[2]-x[2]
            belief=b*scale*distribution192()+a*(prior191(kind).÷(3603600÷scale))
            v=solve192(Case192(;d=4,k,gap=rule==:two ? 2 : 0,belief=heap192(belief)))
            @test (v.low*scale,v.high*scale)==(y[1],x[1])
        end
    end
    # Binomial vote counts, independent of the sequential recursion.
    for g in 0:4,prior in (1//4,1//2,3//4),acc in (1//2,3//4,1//1),cost in 0:1
        z=0//1
        for j in 0:g
            a=acc^j*(1-acc)^(g-j)*(10-cost*g)
            b=acc^(g-j)*(1-acc)^j*(-6-cost*g)
            z+=binomial(g,j)*max(0,prior*a+(1-prior)*b)
        end
        @test z==vote196(prior,acc,:each,g,cost,false)[1]
    end
    @test vote196(1//4,3//4,:each,0,1,true)[2]==57//64
    @test vote196(3//4,3//4,:each,0,1,true)[2]==-2
    @test vote196(1//4,3//4,:one,1,0,false)[2]==0
    @test vote196(1//4,3//4,:one,2,0,false)[2]==3//4
    @test vote196(1//4,3//4,:one,2,1,false)[2]==0
    rows=[split(x,',') for x in split(chomp(generated[7]),'\n')[2:end]]
    for k in 0:1,p in 0:1,equal in (false,true),a in 0:1
        subset=filter(x->x[1]==string(k) && x[2]==string(p) && (x[8]=="6")==equal && x[9]==string(a),rows)
        @test length(subset)==7
        @test sum(parse(Int,x[6]) for x in subset)==11944
        @test all(x->x[10]==x[11]==x[12],subset)
        if (k,p,a)==(1,0,1)
            mass=sum(parse(Int,x[6])*parse(Int,x[12])//parse(Int,x[7]) for x in subset)
            @test mass==(equal ? 4185881//512 : 4384)
        end
    end
    for line in split(chomp(generated[2]),'\n')[2:end]
        a=split(line,',')
        den,v,s,b,p=parse.(Int,a[9:13])
        @test -1<=v<=p<=den
        if a[3]=="1" && v>=0
            @test (v,0)==(s,b)
        end
    end
end
