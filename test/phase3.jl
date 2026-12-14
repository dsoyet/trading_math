using Test
include("../experiments/phase3.jl")
include("../experiments/read3.jl")
@testset "phase 3 cross-model checks" begin
    g=rows3("summary062.csv")
    @test length(g)==64*66
    @test count(z->z.interaction==0 && z.separate==1 && z.bothcost==1,g)==81
    for (m,n,counts) in [(0,64,[52,5,21,39,24,26,42,14]),(2,62,[59,2,25,33,23,31,61,1]),(8,63,[58,1,22,35,15,43,50,7])]
        r=filter(x->x.mask==m && x.v>0,rows3("E062.csv"))
        @test length(r)==n
        @test [count(z->100parse(Int,split(z.scores,':')[j])<99z.v,r) for j=2:9]==counts
    end
    @test count(z->z.greedy<z.best,rows3("E063.csv"))==57
    @test count(z->z.single<z.best,rows3("E076.csv"))==534
    for (risk,n,cl,pl) in [(0,119,77,54),(1,97,75,55)]
        r=filter(t->t.risk==risk && t.C>0,rows3("E078.csv"))
        @test (length(r),count(t->t.rt=="1//1",r),count(t->t.r=="1//1",r))==(n,cl,pl)
    end
    for t in rows3("E068.csv")
        @test t.v==(t.l==2 ? 2t.m : 0)
    end
end
module Overlap
include("t80.jl")
end

@testset "paired ticket constraints" begin
    r=rows3("E080.csv")
    @test length(r)==2*64*2*2*16
    g=groups3(z->(z.i,z.side,z.kind,z.pct),r)
    for (_,a) in g
        v=sort(a;by=z->z.mask)
        @test [z.mask for z in v]==0:15
        @test all(z->z.upper==z.lower>=0 && (z.positive>0)==(z.lower>0) && z.nonempty>=z.positive,v)
        for field in (:lower,:nonempty,:positive)
            @test all(getproperty(v[m+1],field)>=getproperty(v[(m|b)+1],field) for m=0:15 for b in (1,2,4,8))
        end
    end
    @test [z.lower for z in rows3("E081.csv")]==[fill(8,15);6]
    a=rows3("E083.csv")
    @test length(a)==48*2*72
    @test all(z->z.upper==z.lower && z.minA<=z.maxA && z.minN<=z.maxN && z.minDD<=z.maxDD,a)
    @test all(z->z.lower<=z.upper,rows3("E084.csv"))
end
@testset "ordering and reliability" begin
    for z in rows3("E099.csv")
        @test z.s*(z.signroot-z.mix)<=0
    end
    for z in rows3("E100.csv")
        @test z.feasible==(z.j==-3)
    end
    for z in rows3("E101.csv")
        @test z.feasible==(z.kind!="apart")
    end
    for z in rows3("E102.csv")
        @test z.balanced*z.q>0 && z.balanced==z.q÷gcd(z.S,z.q)
        @test z.rho5>0 ? z.minimums==z.balanced==z.both : z.rho5<0 ? z.both in (0,z.balanced) : z.both==z.balanced
    end
    r=rows3("E103.csv")
    @test all(i->r[i].x*r[i+1].q<=r[i+1].x*r[i].q && r[i].y*r[i+1].q>=r[i+1].y*r[i].q,1:3)
    @test last(r).lo>last(r).b
    s=rows3("E104.csv")
    @test maximum(z.dh for z in s if z.s<0)<minimum(z.dl for z in s if z.s>0)
end
@testset "execution recovery" begin
    for f in ("E105.csv","E106.csv")
        x,y,z=rows3(f)
        @test y.high<x.low<=x.high<z.low
        @test x.margin>0 && x.mullo>0
        @test (x.branch=="runs")== (min(x.s1,x.s2)<max(x.l1,x.l2)+1)
    end
    a=rows3("E107.csv")
    for (_,v) in groups3(z->(z.n,z.e,z.a,z.pct),a)
        x,y=sort(v;by=z->z.free)
        @test x.total<=y.total && x.best<=y.best
        @test (x.best<y.best)==(x.n>12)
        @test (100x.best<y.pct*y.best)==(y.wlo>0)
    end
    for (_,v) in groups3(z->z.t,rows3("E108b.csv"))
        @test v[1].lower>v[2].upper
    end
end
@testset "feedback and precision" begin
    for i in (109,111,112,115,116)
        @test all(z->z.lower==z.upper,rows3("E$i.csv"))
    end
    @test all(z->z.none<=z.full,rows3("E110.csv"))
    for (_,a) in groups3(z->(z.K,z.joint),rows3("E115.csv"))
        @test issorted([z.lower for z in sort(a;by=z->z.k)])
    end
    a=rows3("E113.csv")
    b=rows3("E114.csv")
    @test length(a)==8192 && length(b)==6912
    @test all(z->z.none<=z.late<=z.full && (z.kind=="joint" ? z.entry==z.full : z.entry==z.none && z.late==z.full),a)
    @test all(z->z.none<=z.late<=z.bit<=z.full && (z.none==0)==(z.full==0) && (z.D>0 || z.none==z.full),b)
    @test all(z->z.single<=z.double,rows3("E117.csv"))
    frac(s)=s isa Integer ? s : //(parse.(Int,split(s,"//"))...)
    @test all(z->frac(z.lo)<=frac(z.w)<=frac(z.hi),rows3("E118.csv"))
    key(z)=(z.i,z.side,z.kind,z.pct)
    t=Dict(key(z)=>z for z in rows3("E119.csv"))
    u=rows3("E120.csv")
    @test length(t)==length(u)==512
    for z in u
        y=t[key(z)]
        @test y.whole<=frac(y.scaled)<=frac(y.regular)<=frac(y.full)
        @test y.full==z.full && y.coarse==z.coarse
        @test frac(z.coarse)<=frac(z.L)<=frac(z.T)<=frac(z.full) && frac(z.coarse)<=frac(z.D)<=frac(z.full)
    end
    @test all(z->frac(z.lo)<=frac(z.hi),rows3("E121.csv"))
end
@testset "covers and drawdown area" begin
    key(z)=(z.i,z.side,z.kind,z.D,z.layer,z.den)
    a=Dict(key(z)=>z for z in rows3("E122.csv"))
    b=rows3("E123-check.csv")
    @test length(a)==length(b)==680
    @test all(t->a[key(t)].lo==t.hi==a[key(t)].hi,b)
    @test all(z->z.size==sum(binomial(z.q,i) for i=0:z.r),rows3("E123.csv"))
    for line in readlines(joinpath(phase3,"E124.csv"))[2:end]
        x=split(line,',')
        A,U=parse.(BigInt,x[5:6])
        @test x[2]=="independent" ? A==U : A<U
    end
    c=rows3("E125.csv")
    @test length(c)==340 && all(z->z.area<z.envelope,c)
    @test count(z->z.pct==95 && z.rev>0,c)==52
    @test sum(z.count for z in c if z.pct==95)==4701
    pairs=groups3(t->(t.i,t.side,t.kind,t.D),c)
    @test count(g->last(g)[1].area>last(g)[2].area,pairs)==49
end
@testset "Gaussian certificate consistency" begin
    key(t)=(t.k,t.h,t.r,t.j)
    vals=Dict{NTuple{4,Int},NamedTuple}(key(t)=>t for t in rows3("E054.csv"))
    for file in ("E071.csv","E127.csv","E128.csv")
        v=rows3(file)
        if file!="E128.csv"
            @test Set(key.(v))==Set(key(t) for t in values(vals) if t.state=="open")
        else
            @test key.(v)==key.(rows3("E127.csv"))
        end
        for t in v
            u=vals[key(t)]
            @test max(t.lo,u.lo)<=min(t.hi,u.hi)
            if file!="E071.csv"
                @test t.hi<0 || t.lo>0
            end
            vals[key(t)]=t
        end
    end
    @test all(t->t.state!="open",values(vals))
    for (_,a) in groups3(t->(t.k,t.h,t.r),collect(values(vals)))
        @test (only(t for t in a if t.j==0).hi<0)==any(t->t.hi<0,a)
    end
end
@testset "duration certificates" begin
    z=last(rows3("E129.csv"))
    @test z.lo>0.0741892 && z.rlo>1.34846
    @test all(t->t.l%t.m!=0 || t.var=="0//1",rows3("E130.csv"))
    a=rows3("E131.csv")
    @test [t.m for t in a if t.lower>0]==collect(11:2:4095)
    @test [t.m for t in rows3("E132.csv") if t.lower>0]==[5,7,9]
    @test last(rows3("E133.csv")).lower>0.00924
    b=rows3("E134.csv")
    @test [t.m for t in b]==collect(3:2:127)
    @test all(t->t.lower==t.pos-t.neg && 0<t.lower<t.unit,b)
    @test argmin(t->t.lower,b).m==11
end
@testset "total variation identity" begin
    a=rows3("E135.csv")
    @test sum(t.count for t in a)==3276
    parseq(s)=//(parse.(Int,split(s,"//"))...)
    for z in a
        @test parseq(z.energy)+parseq(z.cost)==parseq(z.w)*z.n*8*3^(z.n-1)
    end
    b=only(rows3("E136.csv"))
    @test 0.17370<b.lo<b.hi<1.29926
    @test b.rlo<=3/b.hi<3/b.lo<=b.rhi
end
@testset "area, duration and FIFO" begin
    a=rows3("E138.csv")
    @test length(a)==32
    @test all(t->t.status=="EXACT" && t.A<=t.U && (t.charge=="true" ? t.U==t.M*t.A : t.tail<t.M || t.U<=3t.A),a)
    b=rows3("E145.csv")
    @test length(b)==120
    @test all(t->t.status=="COMPLETE" && t.bycount<t.bytime && 0<t.f50<=min(t.f25,t.f20) && max(t.f25,t.f20)<=1 && (t.m<=625 ? t.f25>=t.f20 : t.f25<=t.f20),b)
    @test only(rows3("E146-23.csv")).pass=="certified"
end
@test all(k->only(rows3("E148-$k.csv")).pass=="certified",1:3)
@testset "direction feedback" begin
    a=rows3("E149.csv")
    @test length(a)==36
    @test all(t->t.hi-t.lo==t.n && t.lo>=t.fixed>=max(t.fast,t.safe),a)
    b=only(t for t in a if t.k==2 && t.n==65536 && t.B==12)
    @test b.lo>10b.fast && b.lo-b.fixed>.1*(1<<56)
end
@testset "feedback occupation" begin
    a=rows3("E150.csv")
    @test length(a)==12
    @test all(t->t.M<=6483224 && 0<t.ratio<1 && t.band>0,a)
end
@testset "chance feedback" begin
    a=rows3("E151.csv")
    @test length(a)==12
    @test all(t->0<=t.hi-t.lo<70000 && 20*(t.p2+t.n)<=1<<56,a)
    for t in a
        t.B==16 && continue
        z=only(z for z in rows3("E149.csv") if z.k==2 && z.B==t.B && z.n==t.n)
        @test 64t.hi>=z.lo
    end
end
@testset "timing of deterioration" begin
    a=rows3("E152.csv")
    @test length(a)==208 && count(t->t.adapt>t.fixed,a)==150
    b=rows3("E153.csv")
    @test length(b)==4560 && count(t->t.block<t.hit,b)==113
    for t in filter(t->t.b==2 && t.n==5 && t.m==2,b)
        p,q=t.p//16,t.q//16
        @test (t.hit-t.block)//16^5==max(0,(q-p)*(p-q*(1-p+p^2)))
    end
end
