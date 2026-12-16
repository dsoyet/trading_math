using Test
include("../experiments/figures163.jl")
include("../experiments/E166.jl")
include("../experiments/E167.jl")
include("../experiments/E168.jl")
module PhaseOne
include("../src/solve.jl")
end
# Literal fills and marks. No Bellman summaries.
function replay163(r,b,j,ds,acc)
    _,e,m=acc
    y=peak=worst=low=pos=0
    d=(m-e)//m
    at=0
    for (u,a) in enumerate(b.plans[j])
        a==1 && break
        t,_,x,z=b.arcs[a]
        h=256+128t+ds[u]
        @assert h>=at && x==pos
        for i in at+1:h
            y+=pos*r[i]
            peak=max(peak,y)
            low=min(low,y)
            worst=min(worst,5y-4peak)
            m=max(m,e+y)
            d=max(d,(m-e-y)//m)
        end
        y-=abs(z-x)
        d=max(d,(m-e-y)//m)
        low=min(low,y)
        worst=min(worst,5y-4peak)
        at=h
        pos=z
    end
    @assert pos==0
    Cash163(y,low,worst,5y-4peak),d
end
function direct163(r,b,j,kind,k,acc;firstclock=nothing)
    choices=map(b.plans[j]) do a
        a!=1 && (kind in (:joint,:ind,:mix) || kind163(b.arcs[a])==kind) ? (-k:k) : (0:0)
    end
    best=inf163
    dd=0//1
    for ds in Iterators.product(choices...)
        firstclock!==nothing && ds[1]!=firstclock && continue
        kind==:mix && minimum(ds)<0<maximum(ds) && continue
        kind==:joint && !all(a->b.plans[j][a]==1 || ds[a]==ds[1],1:4) && continue
        x,v=replay163(r,b,j,ds,acc)
        best=worst163(best,x)
        dd=max(v,dd)
    end
    best,dd
end
function policy163(r,b,kind)
    groups=Dict{Tuple{Int,Int,Int},Int}()
    for j in 2:length(b.plans)
        t,_,_,y=b.arcs[b.plans[j][1]]
        for d in -1:1
            x,_=direct163(r,b,j,kind,1,accounts163[2];firstclock=d)
            good163(x,accounts163[2]) || continue
            key=(t,y,d)
            groups[key]=max(get(groups,key,0),x.g)
        end
    end
    maximum((minimum(get(groups,(t,y,d),0) for d in -1:1) for (t,y,_) in keys(groups));init=0)
end
@testset "Event bands, direct replay and T1" begin
    r=path163(1)
    b=book163(r)
    @test length(b.plans)==49281
    @test length(book163(r,10,1).plans)==362561
    bands=bands163(r,b)
    each163(r,b,2) do kind,k,s
        k==2 || return
        for j in (1,210,2088,39618,48408),acc in (accounts163[2],accounts163[10],(:U,8,8))
            x,dd=direct163(r,b,j,kind,k,acc)
            @test s[j]==x
            num,den=actual163(r,b,j,kind,k,acc,x,bands)
            @test num//den==dd
            @test good163(x,(:P,acc[2],acc[3]))==(dd<=1//5)
        end
    end
    for (i,j,k) in ((16,39618,256),(3,8663,64),(1,2088,32))
        p=path163(i)
        q=zeros(Int,1280)
        c=0
        for l in b.plans[j]
            l==1 && break
            t,u,x,z=b.arcs[l]
            z!=0 && (q[128t+1:128u].=z)
            c+=abs(z-x)
        end
        v=PhaseOne.spectrum(p[257-k:1536+k],q).-c
        @test v==[first(replay163(p,b,j,ntuple(_->d,4),accounts163[2])).g for d in -k:k]
        @test maximum(v)>=minimum(v)
    end
    small=book163(r,3,4)
    for h in (:joint,:ind,:mix,:entry)
        @test policy163(r,small,h)==feedback164(small,bands163(r,small),h,1;accounts=(2,))[1,1]
    end
    # Touching clock windows: open, add, cut and close in nominal order.
    j=findfirst(q->q[4]!=1 && all(i->b.arcs[q[i]][1]==i-1,1:4),b.plans)
    p=local163(b,menus163(bands,64),:ind)[j]
    w,_=replay163(r,b,j,(64,-64,64,-64),accounts163[2])
    @test worst163(w,p)==p
end
@testset "Timing evidence" begin
    names=("E163","E164","E165","E166","E167","E168")
    raw=map(n->replace(read(joinpath(@__DIR__,"../results",n*".csv"),String),"\r"=>""),names)
    @test batch163()==raw[1]
    @test batch164()==raw[2]
    @test batch163(true)==raw[3]
    @test batch166()==raw[4]
    @test output167()==raw[5]
    @test batch168()==raw[6]
    data=map((n,s)->read163(n;body=s),names,raw)
    d,f,extra,a,free,hours=data
    @test tables163(data...)==replace(read(joinpath(@__DIR__,"../PHASE4_TIMING_TABLES.md"),String),"\r"=>"")
    @test svg163(d)==replace(read(joinpath(@__DIR__,"../results/timing163.svg"),String),"\r"=>"")
    @test all(x->x.account!=:U || !(x.kind in (:entry,:ind)) || x.fixed==x.adaptive,f)
    @test all(x->x.fPositive<=x.positive && x.fOwnHalf<=x.ownHalf && x.fAhalf<=x.Ahalf,a)
    limits=Dict((x.path,x.kind,x.account,x.e,x.mode)=>x for x in a)
    groups=Dict{NTuple{6,Any},eltype(d)}()
    for x in d
        key=(x.path,x.kind,x.account,x.e,x.mode,x.cap)
        @assert x.now<=x.U<=x.upper && x.now<=x.base
        @assert x.safe==0 || x.now>=x.frozen
        if haskey(groups,key)
            old=groups[key]
            @assert old.K<x.K && old.now>=x.now && old.frozen>=x.frozen && old.safe>=x.safe
            @assert old.fddN*x.fddD<=x.fddN*old.fddD && old.floss<=x.floss
            @assert old.xHalf==-2 || (old.xHalf==-1 ? x.xHalf==-1 : x.xHalf==-1 || x.xHalf>=old.xHalf)
        end
        groups[key]=x
        t=get(limits,(x.path,x.kind,x.account,x.e,x.mode),nothing)
        (x.cap!=4 || t===nothing) && continue
        @assert (x.now>0)==(x.K<=t.positive)
        @assert (x.frozen>0 && x.safe==1)==(x.K<=t.fPositive)
        @assert (x.now>=max(1,cld(x.base,2)))==(x.K<=t.ownHalf)
        @assert (x.frozen>=max(1,cld(x.base,2)) && x.safe==1)==(x.K<=t.fOwnHalf)
        if x.kind==:joint && x.K>=256 && x.account==:U
            @assert x.now==t[Symbol("v",x.K)]
        end
    end
    for cap in (2,4,6)
        u=panel163(d,:U,100000,cap)
        for k in ksfor163(:ind)
            v=paired163(u,:ind,k)
            @test all(x->x.A==x.B && 8*x.F==cap*x.A,v)
            @test all(x->x.A<=only(w.A for w in free if w.path==x.path && w.K==k && w.spacing==128),
                [(A=v[i].A,path=i) for i in 1:24])
        end
        for i in 1:24,m in modes163,k in ksfor163(:ind)
            @assert u[(i,:ind,k,m)].now<=u[(i,:mix,k,m)].now<=u[(i,:joint,k,m)].now
        end
    end
    p=panel163(d)
    @test sums163(paired163(p,:joint,512)).C==1566
    @test paired163(p,:joint,256)[16].C==4 && paired163(p,:joint,256)[16].B==0
    @test maximum(t.positive for t in a if t.kind==:joint)==1207
    @test all(x->x.C50<=x.A==x.B && x.F50*2==x.A,free)
    @test all(x->x.A==x.B && 2*x.C==x.A,filter(x->x.hold==128,hours))
end
include("../experiments/E169.jl")
@testset "Mode-specific capital and horizons" begin
    src=read163("E163")
    own=read163("E169")
    @test batch169()==replace(read(joinpath(@__DIR__,"../results/E169.csv"),String),"\r"=>"")
    p=panel163(src,:P,200)
    r=panel163(src,:R,200)
    u=panel163(src)
    for row in own
        key=(row.path,row.kind,row.K,row.mode)
        @assert row.own==u[key].now
        for a in (100,99,95)
            x=row[Symbol("P",a)]
            y=row[Symbol("R",a)]
            @assert x>=5y
            @assert (x==0)==(100*p[key].now>=a*row.own)
            @assert (y==0)==(100*r[key].now>=a*row.own)
        end
    end
    @test length(own)==8352
    @test count(x->x.kind==:joint && x.K==64 && x.account==:P && x.e==200 && x.mode==:A && x.safe==1,src)==0
    @test sum(u[(i,:joint,64,:A)].now for i in 1:24)==31318
    @test sum(u[(i,:entry,64,:C)].now-u[(i,:entry,64,:D)].now for i in 1:24)==1166
    # C56: enumerate the two holding periods including no trade.
    function example56(entry,add,ban)
        best=0
        for x in -1:1,y in -2:2
            x*y<0 && continue
            x==0 && abs(y)>1 && continue
            inc=abs(y)>abs(x) && x!=0
            ban && inc && x>0 && continue
            price=(x==0 && entry || inc && add) && y>x ? 5 : -1
            best=max(best,10y-(y-x)*price-abs(x)-abs(y-x)-abs(y))
        end
        best
    end
    @test [example56(x,y,b) for (x,y) in ((false,false),(true,false),(false,true)),b in (false,true)]==[17 9;17 8;11 9]
end
@testset "Report rows, lifecycle, opportunity retention" begin
    d=read163("E163")
    report=read(joinpath(@__DIR__,"../REPORT_PHASE4_TIMING.md"),String)
    u=panel163(d)
    for k in radii163
        v=paired163(u,:joint,k)
        s=sums163(v)
        @test occursin("|"*join((k,values(s)[1:6]...,count(x->x.B>0,v),count(x->x.C>0,v)),"|")*"|",report)
    end
    for (label,h,k) in (("准确",:joint,0),("共同 16",:joint,16),("共同 64",:joint,64),("独立 64",:ind,64))
        sums=[sum(x.now for x in d if x.kind==h && x.K==k && x.mode==:A && x.account==z && x.e==e) for (z,e,_) in accounts163[[1,2,6,4,8,10,11]]]
        @test occursin("|"*join((label,sums...),"|")*"|",report)
    end
    for (label,h,k) in zip(("准确 K=0",clocknames163...),(:joint,kinds163...),(0,ntuple(_->64,7)...))
        s=sums163(paired163(u,h,k))
        vals=(s.A,s.B,s.C,s.A-s.B,s.C-s.F,s.C-s.D,s.C-s.E,s.C-s.D-s.A+s.L,s.C-s.E-s.A+s.G)
        @test occursin("|"*join((label,vals...),"|")*"|",report)
    end
    @test all(x->x.account!=:P || 5*x.ddN<=x.ddD,d)
    @test all(x->x.account!=:R || x.loss<=40,d)
    @test all(x->x.account!=:P || x.e!=960 || x.now==0,d)
    @test all(x->x.account!=:R || x.safe==(x.floss<=40),d)
    @test all(x->x.account!=:P || x.safe==(5*x.fddN<=x.fddD),d)
end
