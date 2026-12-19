using Test
include("../experiments/E208.jl")
include("../experiments/figures201.jl")
# Independent expansion: signed cash pulses in chronological order.
function ledger201(r,p,i,j,joint)
    start=p.e+i
    stop=p.x+j
    extra=p.e+5+(joint ? i : 0)
    y=Int[-p.q*fee201]
    for t in start:stop
        if t==extra && p.add>0
            push!(y,-fee201)
        end
        if t<stop
            push!(y,r[t+17]*(p.q+p.add*(t>=extra)))
        end
    end
    push!(y,-fee201*(p.q+p.add))
    v=cumsum([0;y])
    v[end],maximum(accumulate(max,v).-v)
end
function audit201(s)
    t=curves206(s)
    groups=unique(x[1] for x in keys(t))
    for g in groups,raw in 0:1,side in ("L","R"),k in 0:5
        getrow(m)=t[(g,raw,side,"equal",m,k)]
        x=getrow("joint")
        y=getrow("ind")
        a=getrow("entry")
        b=getrow("exit")
        @test isapprox(x[6],y[6],atol=2e-9)
        @test isapprox(a[6]+b[6]-t[(g,raw,side,"equal","joint",0)][6],x[6],atol=3e-9)
        @test y[13]<=x[13]+1e-9 && y[18]<=x[18]+1e-9
        @test x[11]>=x[13]-1e-9
        @test isapprox(x[4]*x[2]/x[1],x[7],atol=2e-9)
        @test x[4]>=x[5]>=x[20] && x[16]>=0
        @test raw==1 || x[17]==0
    end
    for g in groups
        v=[t[(g,0,"R","equal","joint",k)] for k in 0:16]
        @test issorted(getindex.(v,13),rev=true)
        @test issorted(getindex.(v,18),rev=true)
        @test issorted(getindex.(v,16))
    end
end
@testset "Frozen windows" begin
    a,b,c,d=synthetic201()
    for (f,v) in zip(("E201.csv","E202.csv","E203.csv","E204.csv","E205.csv","E206.csv","E207.csv","shift201.svg","shift201all.svg"),
                     (a,b,c,d,exact205(),changes206(a),leave207(d),figures201(a)...))
        @test read(joinpath(out,f),String)==v
    end
    @test read(joinpath(out,"E208.csv"),String)==more208()
    audit201(a)
    os=tickets201(1,sample("D003-099"),10000,1000)
    @test !isempty(os)
    for o in os[1:min(8,end)],side in (:L,:R),clock in (:equal,:short,:deadline),rule in (:one,:two,:up,:down)
        p=plan201(o,side,clock,rule)
        p.q==0 && continue
        r=ticks201(o,false)
        for (i,j) in ((-5,5),(5,-5),(-1,2),(0,0),(3,3))
            @test ledger201(r,p,i,j,false)==trade201(r,p,i,j,false)
        end
        for k in (-16,-4,0,6,16)
            @test ledger201(r,p,k,k,true)==trade201(r,p,k,k,true)
        end
        # Worst independent endpoints select expensive buy and cheap sale.
        if rule==:one
            v=cumsum([0;r])
            @test minimum(trade201(r,p,i,j,false)[1] for i in -5:5 for j in -5:5)==
                minimum(v[p.x+12:p.x+22])-maximum(v[p.e+12:p.e+22])-2fee201
        end
    end
    # Prefix causality: adversarially replace the entire unobserved suffix.
    r=sample("D001-001")
    for o in tickets201(1,r,10000,1000)
        q=copy(r)
        q[1001+o.at+(o.lag<0 ? 6 : o.lag):end].=999
        o2=only(filter(x->x.at==o.at,tickets201(1,q,10000,1000)))
        @test o.lag==o2.lag
        @test plan201(o,:R,:equal)==plan201(o2,:R,:equal)
    end
    for line in split(chomp(exact205()),'\n')[2:end]
        p,side,mode,k,den,n,w,hit,g,solid,secure=split(line,',')
        mass=parse(Int,n)
        @test 0<=parse(Int,secure)<=parse(Int,solid)<=parse(Int,w)<=mass<=parse(Int,den)
        if mode=="point"
            rho=parse(Int,p)/2-1
            diff=(side=="L" ? -1 : 1)*sum(rho^t for t in 1+parse(Int,k):4+parse(Int,k))
            @test parse(Int,g)/(10mass)≈diff-0.2
        end
        if p=="2" && mode=="joint" && k=="2"
            @test parse(Int,w)/mass==(side=="L" ? 17/80 : 7/16)
            @test parse(Int,g)/(10mass)==(side=="L" ? -0.8 : 0.4)
        end
    end
end
