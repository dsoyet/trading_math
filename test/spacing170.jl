using Test
include("../experiments/figures170.jl")
include("../experiments/E171.jl")
include("../experiments/E173.jl")
function replay173(p,t,h,x,y,g,kind,k)
    function gain(d,u,v)
        a=t+d
        b=max(a,t+g+u)
        c=max(b,t+h+v)
        x*(p[257+b]-p[257+a])+y*(p[257+c]-p[257+b])-abs(x)-abs(x-y)-abs(y)
    end
    minimum(gain(d,u,v) for d in -k:k for u in -k:k for v in -k:k if
        kind==:ind || (kind==:joint ? d==u==v : min(d,u,v)>=0 || max(d,u,v)<=0))
end
@testset "Ordered queue, precision and gap masks" begin
    r=path163(1)
    p=[0;cumsum(r)]
    for kind in (:ind,:mix,:joint),g in (1,3,5),x in (-4,2),y in sign(x).*(2,6)
        @test gain173(p,0,6,x,y,g,kind,4)==replay173(p,0,6,x,y,g,kind,4)
    end
    @test precision171(:count,3,2,0,0,2)==36
    @test precision171(:elapsed,2,1,0,64,1)==64
    @test precision171(:elapsed,2,1,0,-64,1)==16
    b=book163(r)
    m=meta170(b,r)
    for (target,dt) in (((2,4,6,0),128),((4,2,6,0),256),((4,2,4,0),256))
        j=findfirst(q->ntuple(l->b.arcs[q[l]][4],4)==target &&
            ntuple(l->b.arcs[q[l]][1],4)==(0,1,2,4),b.plans)
        @test m[j][1:2]==(512,dt)
    end
    @test all(allowed163(h,4,8*4+4) for h in (:C,:D,:E))
end
@testset "E168 anchor and exhaustive spacing evidence" begin
    d=read163("E170")
    z=panel170(d)
    old=Dict((x.path,x.hold,x.kind,x.K)=>x for x in read163("E168"))
    @test all(x->x.now==old[(x.path,x.H,x.kind,x.K)][x.mode],
        filter(x->x.account==:U && x.cap==4 && x.dp==x.dt==0 && x.mode!=:Z && x.K<=256,d))
    @test all(x->x.base>=x.now>=0 && (x.safe==0 || x.frozen<=x.now) &&
        x.l95<=x.l99<=x.l100<=x.frozen<=x.u100<=x.u99<=x.u95 &&
        x.n95>=x.n99>=x.n100>=1 && x.b95>=x.b99>=x.b100>=1,d)
    @test all(x->x.account!=:P || (5x.ddN<=x.ddD && (x.safe==1)==(5x.fddN<=x.fddD)),d)
    @test all(x->x.account!=:R || (x.loss<=40 && (x.safe==1)==(x.floss<=40)),d)
    ix=Dict((x.path,x.H,x.kind,x.K,x.account,x.e,x.m,x.mode,x.cap,x.dt,x.dp)=>x for x in d)
    @test length(ix)==length(d)
    function check(x)
        at(g=x.dt,a=x.account,e=x.e,m=x.m,mode=x.mode,dp=x.dp)=ix[(x.path,x.H,x.kind,x.K,a,e,m,mode,x.cap,g,dp)]
        y=at(0)
        x.dt==128 && (x.now,x.j,x.f)!=(y.now,y.j,y.f) && return false
        x.now<=y.now && x.base<=y.base || return false
        x.dp>0 && x.now>at(x.dt,x.account,x.e,x.m,x.mode,0).now && return false
        x.e==100000 && x.now!=at(x.dt,:U,200,200).now && return false
        x.account==:R && x.m==240 && x.now!=at(x.dt,:R,200,200).now && return false
        x.mode in (:D,:E) && x.now>at(x.dt,x.account,x.e,x.m,:C).now && return false
        x.dt==x.H && x.now!=at(x.dt,x.account,x.e,x.m,:C).now && return false
        x.start>=0 && !(0<=y.start<=x.start) && return false
        true
    end
    @test all(check,d)
    @test all(x->x.loss<=8,filter(x->x.account==:P && x.m==240,d))
    for (name,f) in (("E170",study170),("E171",study171),("E172",radius170),("E173",study173))
        ref=read(joinpath(@__DIR__,"../results/"*name*".csv"),String)
        body=fill("",24)
        Threads.@threads for i in 1:24
            body[i]=f(i)
        end
        ok=join(body)==split(replace(ref,"\r"=>""),'\n',limit=2)[2]
        @test ok
    end
    for x in read163("E172")
        @assert -1<=x.lo<=x.frozen<=x.hi<=x.now<2048
        for k in (0,kk170...)
            y=z[(x.H,k,x.dt,x.mode,:joint)][x.path]
            @assert (y.now>=x.target)==(x.now>=k) && (y.frozen>=x.target)==(x.frozen>=k)
        end
    end
    v=read163("E171")
    @test all(x->x.adaptive>=x.now,v)
    @test all(x->x.lambda4!=4 || x.now==ix[(x.path,x.H,:ind,64,x.account,200,200,x.mode,4,x.dt,0)].now,v)
    @test all(x->x.account!=:U || x.kind!=:count || x.adaptive==x.now,v)
    w=read163("E173")
    tab=Dict((x.path,x.kind,x.mode,x.dt,x.actual)=>x for x in w)
    @test all(x->x.now<=tab[(x.path,x.kind,x.mode,x.dt,0)].now,w)
    @test all(x->x.kind!=:joint || x.now==tab[(x.path,x.kind,x.mode,x.dt,0)].now,w)
    @test all(x->x.dt!=16 || x.actual==0 || x.kind!=:ind ||
        x.now<=tab[(x.path,:ind,x.mode,128,0)].now,w)
    for (path,fn) in (("results/spacing170.svg",figure170),("PHASE4_SPACING_TABLES.md",tables170))
        expected=replace(read(joinpath(@__DIR__,"..",path),String),"\r"=>"")
        @test isequal(fn(z),expected)
    end
end
@testset "Paired report rows and counterexamples" begin
    report=read(joinpath(@__DIR__,"../REPORT_PHASE4_SPACING.md"),String)
    has(vals)=occursin(replace("|"*join(vals,"|")*"|","-"=>"−"),report)
    z=panel170(read163("E170"))
    for (h,g) in ((512,0),(512,256),(512,384),(1024,0),(1024,256),(1024,768))
        c,d,e,a=[z[(h,64,g,m,:joint)] for m in (:C,:D,:E,:Z)]
        v=[x.now-y.now for (x,y) in zip(d,e)]
        C,D,E,Z=[sum(x->x.now,t) for t in (c,d,e,a)]
        wins=join([count(x->sign(x)==i,v) for i in (1,0,-1)],"/")
        @test has((h,g,C-D,C-E,D-E,sum(abs,v),wins,C+Z-D-E))
    end
    for (h,g) in ((512,0),(512,256),(512,384),(512,512),(1024,0),(1024,256),(1024,768),(1024,1024))
        a=z[(h,64,g,:C,:joint)]
        v=[x.frozen-y.frozen for (x,y) in zip(a,z[(h,64,0,:C,:joint)])]
        wins=join([count(x->sign(x)==i,v) for i in (1,0,-1)],"/")
        vals=[sum(x->x[k],a) for k in (:base,:now,:frozen,:l100,:u100,:l99,:u99,:l95,:u95)]
        @test has((h,g,vals[1:3]...,[join(vals[i:i+1],"–") for i in (4,6,8)]...,wins))
    end
    for (g,l,u) in ((0,1176,1176),(256,1238,1238),(384,338,666),(512,666,666))
        x=z[(512,64,g,:C,:joint)][14]
        @test (x.l95,x.u95)==(l,u)
    end
    for (i,n,m) in ((4,-36,56),(17,10,-464))
        @test [z[(512,64,g,:D,:joint)][i].now-z[(512,64,g,:E,:joint)][i].now for g in (0,256)]==[n,m]
    end
    p=read163("E171")
    for h in (512,1024),g in (0,256),k in (:count,:elapsed)
        t=[x for x in p if x.H==h && x.dt==g && x.mode==:C && x.account==:U && x.kind==k]
        values=[sum(x.now for x in t if x.lambda4==l) for l in 4:-1:1]
        @test has((h,k==:count ? "次数" : "等待",g,values...,sum(x.adaptive-x.now for x in t if x.lambda4==1)))
    end
end
