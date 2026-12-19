using Test
include("../experiments/E213.jl")
csv209(name)=[split(s,',') for s in readlines(joinpath(out,name))[2:end]]

# Independent integer ledger. Remove increases by original index and reject
# reversals of adjustment semantics. No simulator is used in this certificate.
function ledger210(q,x,skip)
    peak=cash=200
    last=old=0
    for t in 1:6
        a=t<=5 ? q[t] : 0
        b=t in skip ? last : a
        if !(t in skip) && old>0 && a>0 && a!=old
            sign(b-last)==sign(a-old) || return nothing
        end
        old=a
        cash-=abs(b-last)
        5cash>=4peak || return nothing
        t<=5 && (cash+=b*x[t])
        peak=max(peak,cash)
        5cash>=4peak || return nothing
        last=b
    end
    cash-200
end
function certificate210()
    pairs=Tuple{Int,Int}[]
    exceptions=Tuple[]
    for q in Iterators.product(ntuple(_->0:2:8,5)...)
        a=[t for t=2:5 if q[t]>q[t-1]>0]
        base=[ledger210(q,x,()) for x in branches210]
        nothing in base && continue
        push!(pairs,(minimum(base),Int(q[1]>q[2]<q[3])))
        # For one branch, every conditional mean at m missed adds <= 608
        # implies the same bound for every independent omission probability.
        supported=true
        bounded=false
        for x in branches210
            totals=zeros(Int,length(a)+1)
            for m=0:2^length(a)-1
                skip=[a[i] for i in eachindex(a) if !iszero(m & (1<<(i-1)))]
                z=ledger210(q,x,skip)
                if isnothing(z)
                    supported=false
                    break
                end
                totals[length(skip)+1]+=z
            end
            bounded |= all(totals[i+1]<=608binomial(length(a),i) for i=0:length(a))
        end
        supported && !bounded && push!(exceptions,q)
    end
    @test length(pairs)==957
    @test maximum(first,pairs)==620
    @test maximum(v for (v,b) in pairs if b==0)==476
    @test count(r->r[1]>=589,pairs)==5
    @test exceptions==[(8,2,8,8,8)]
end

# Independent recursion in rational units, with a separate stopping action.
function exact213(B,j;freeze=false,ban=false)
    memo=Dict{Tuple{Int,Int,Bool},Tuple{Rational{BigInt},Rational{BigInt}}}()
    function f(n,d,loss)
        get!(memo,(n,d,loss)) do
            best=(big(0)//1,big(0)//1)
            for wait in (0,2), len in (1,3)
                (ban && wait>0 || n<wait+len || d+len>B) && continue
                good=f(n-wait-len,max(0,d-len),false)
                bad=f(n-wait-len,d+len,true)
                val=ntuple(2) do k
                    u=freeze && k==1 ? 4 : j
                    p=((loss ? 24 : 8)-(wait==0 ? 0 : u*(loss ? 4 : 1)))//64
                    (1-p)*(good[k]+len)+p*(bad[k]-len)
                end
                val[1]>best[1] && (best=val)
            end
            best
        end
    end
    last(f(32,0,false))
end

@testset "Original definitions and certificates" begin
    certificate210()
    for row in csv209("E213.csv")
        b,j=parse.(Int,row[1:2])
        vals=(exact213(b,j;freeze=true),exact213(b,j),exact213(b,j;ban=true))
        @test collect(vals).*big(64)^32==parse.(BigInt,row[7:9])
    end
    xs=Legacy154.artificial()
    for r in csv209("E212.csv")
        r[3] in ("joint","base") || continue
        i,c=parse.(Int,r[1:2])
        table,_=Legacy154.frontier(xs[i],0,1,Int(r[3]=="joint"))
        @test parse.(Float64,r[[5,7]])==table[:,c==5 ? 1 : 4]
    end
    for g=1:6
        rows=filter(r->r[1]=="F$g",csv209("E215.csv"))
        @test rows[1][2]=="0.000000000" && rows[end][3]=="1.000000000"
        @test issorted([parse(Float64,r[6]) for r in rows])
        @test all(rows[i][3]==rows[i+1][2] for i=1:length(rows)-1)
    end
end

@testset "Direct prices, lengths and leverage" begin
    for r in csv209("E209.csv")
        k,d=parse.(Int,r[1:2])
        p=parse(Float64,r[3])
        total=long=0.
        n=0
        for i=1:8
            v=cumsum([0.;sample(@sprintf("D001-%03d",i))])
            q=[sign(v[t+k+1]-v[t-k]) for t=1001:11000]
            cuts=[1;findall(!iszero,diff(q)).+1;10001]
            n+=length(cuts)-1
            for (a,b) in zip(cuts,cuts[2:end])
                y=q[a]*(v[1000+b+d]-v[1000+a+d])
                total+=y
                b-a>k && (long+=y)
            end
        end
        @test n==parse(Int,r[4])
        @test total*(1-2p)≈parse(Float64,r[6]) atol=1e-7
        if r[7]!="NA"
            @test long/total≈parse(Float64,r[7]) atol=1e-7
        end
    end
    for g=1:6
        os=reduce(vcat,[tickets209(i,sample(@sprintf("D%03d-%03d",g,i)),10000,1000) for i=1:100])
        for row in filter(r->r[1]=="F$g",csv209("E211.csv"))
            m=row[3]
            s=Symbol(row[2])
            d=m=="base" ? 0 : m=="lead5" ? -5 : parse(Int,last(m))
            a=startswith(m,"exit") ? 0 : d
            b=startswith(m,"entry") ? 0 : d
            rule=startswith(m,"up") ? :up : startswith(m,"down") ? :down : startswith(m,"two") ? :two : :one
            v=0.
            for o in os
                p=plan201(o,s,startswith(m,"short") ? :short : :equal,rule)
                p.q==0 && continue
                x=ticks201(o,false)
                v+=p.q*(sum(x[17+p.e+a:16+p.x+b])-2fee201)
                if p.add==1
                    j=17+p.e+5+d+3occursin("late",m)
                    v+=(sum(x[j:16+p.x+b])-2fee201)*(occursin("miss",m) ? .75 : 1.)
                end
            end
            @test v/U201/length(os)≈parse(Float64,row[8]) atol=5.1e-10
        end
    end
    for r in csv209("E214.csv")
        x=Legacy154.artificial()[parse(Int,r[1])]
        lev=parse(Float64,r[2])
        mode=r[3]
        best=0
        for a=2:6,b=a+1:7,q in (-2,-1,1,2)
            lo=typemax(Int)
            for d in 0:1
                i=a+d*(mode in ("shift","entry"))
                j=b+d*(mode in ("shift","exit"))
                e=40 .+ cumsum([0;q.*x[i:j-1]])
                if i>=j || any(5 .* e .< 4 .* accumulate(max,e)) || lev*minimum(e)<100abs(q)
                    lo=-1
                    break
                end
                lo=min(lo,last(e)-40)
            end
            best=max(lo,best)
        end
        @test parse(Float64,r[4])==best
    end
end

@testset "Frozen artifacts" begin
    for (file,f) in (("E209.csv",curve209),("E210.csv",curve210),("E211.csv",curve211),
                     ("E212.csv",curve212),("E213.csv",curve213),("E214.csv",curve214),("E215.csv",curve215))
        @test replace(read(joinpath(out,file),String),"\r\n"=>"\n")==f()
    end
    rows=readlines(joinpath(out,"review-ledger.csv"))[2:end]
    @test length(rows)==length(unique(first(split(s,',')) for s in rows))==528
    for (k,n) in (("T",224),("C",94))
        @test all(any(startswith(s,"\"$k$i\",") for s in rows) for i=1:n)
    end
end

@testset "Same marginals, different joint laws" begin
    @test curve216(join(readlines(joinpath(out,"E211.csv")),"\n"))==join(readlines(joinpath(out,"E216.csv")),"\n")*"\n"
    for r in csv209("E216.csv")
        a,b,c=parse.(Float64,r[6:8])
        @test a<=b+1e-9 && b<=c+1e-9
    end
    os=reduce(vcat,[tickets209(i,sample(@sprintf("D003-%03d",i)),10000,1000) for i=1:100])
    for (t,ref) in ((0,-.046779733),(1,.016705132),(2,.080189997))
        law=filter(k->last(k)>0,[(0,false)=>3+t,(0,true)=>2-t,(5,false)=>5-t,(5,true)=>t])
        ops=[Shock(:shift,law;factor=:joint,pick=first),
             Shock(:flip,law;factor=:joint,pick=last,group=e->0)]
        v=map(os) do o
            p=plan201(o,:R,:equal)
            q=[p.e<=i<p.x ? p.q : 0 for i=-16:37]
            simulate(ticks201(o,false),Rules(capital=1e8,fee=fee201),Plan(o.at,q;source=:causal),ops).stats.expected
        end
        @test mean(v)/U201≈ref atol=1e-9
    end
end
