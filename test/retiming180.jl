using Test
include("../experiments/E180.jl")
include("../experiments/E182.jl")
include("../experiments/E183.jl")
include("../experiments/E185.jl")
include("../experiments/E186.jl")
include("../experiments/figures180.jl")
function direct180(q,t,s,a)
    g=lo=b=peak=old=0
    y,m=a[2:3]
    dd=(m-y)//m
    for i in 1:6
        x=i==6 ? 0 : q[i]
        fee=abs(x-old)
        old=x
        for j in t[i]:(i==6 ? t[i] : t[i+1])
            dx=j==t[i] ? -fee : x*(price180(j,s.time,s.y)-price180(j-1,s.time,s.y))
            g+=dx
            peak=max(peak,g)
            lo=min(lo,g)
            b=min(b,5g-4peak)
            y+=dx
            m=max(m,y)
            dd=max(dd,(m-y)//m)
        end
    end
    g,lo,b,dd
end
@testset "Actual fills and direct mark replay" begin
    @test roles180((8,2,8,4,6))==(0,1,2,1,2,0)
    for h in kinds180
        sc=scenarios180(:shock,h,64)
        for s in sc[[1,end÷2,end]],q in ((8,2,8,8,8),(0,0,6,2,4),(8,0,2,6,8)),a in ac180[[2,3,9]]
            t=times180(q,roles180(q),s,main180,h)
            @test issorted(t) && t[2]<=576<=t[3]
            x=cash180(q,s,t,0)
            @test direct180(q,t,s,a)==(x.g,x.low,x.b,dd180(q,s,t,a))
        end
    end
    for h in (:ind,:learn,:cut,:restore)
        sc=scenarios180(:shock,h,1)
        for side in (1,2)
            scenes=filter(s->s.side==side,sc)
            tab=bands181(first(scenes))
            for q in ((8,2,8,8,8),(0,0,6,2,4),(8,0,2,6,8))
                r=roles180(q)
                v=ind181(q,r,h,1,tab)
                y=reduce(merge180,[cash180(q,s,times180(q,r,s,main180,h),0) for s in scenes])
                @test (v.g,v.a,v.b)==(y.g,y.low,y.b)
            end
        end
    end
end
@testset "Nesting, branch histories and threshold ranges" begin
    d=read174("E180")
    f=read174("E181")
    y=read174("E186")
    lookup=Dict((x.kind,x.K,x.account,x.e,x.peak,x.mode)=>x for x in f)
    fb=Dict((x.K,x.account,x.e,x.peak,x.mode)=>x for x in y)
    @test all(x->x.fixed<=x.feedback && x.bCost>=0 && x.fCost>=0 && x.breaches<=x.n,d)
    for x in f
        if x.K>0
            old=lookup[(x.kind,x.K-1,x.account,x.e,x.peak,x.mode)]
            @assert old.fixed>=x.fixed && old.frozen>=x.frozen && old.safe>=x.safe
        end
        @assert x.account!="R" || x.mode!="A" || x.cost==0
        @assert x.kind!="ind" || x.fixed<=fb[(x.K,x.account,x.e,x.peak,x.mode)].feedback
    end
    for x in d
        x.sample=="shock" || continue
        key=(x.kind,x.K,x.account,x.e,x.peak,x.mode)
        if haskey(lookup,key)
            a=lookup[key]
            @assert (a.fixed,a.frozen,a.safe)==(x.fixed,x.frozen,Int(x.breaches==0))
        end
        p=(x.K,x.account,x.e,x.peak,x.mode)
        if (x.kind=="ind" || x.K==0) && haskey(fb,p)
            @assert fb[p].feedback==x.feedback
        end
    end
    for row in read174("E178")
        (row.p,row.depth,row.up,row.ban,row.level)==(40,32,4,"no128",100) || continue
        v(m)=fb[(0,row.account,row.e,row.m,m)].feedback
        @test (v("U"),v("no128"),v("skipDown"),v("skipUp"))==(row.best,row.restricted,row.skipDown,row.skipUp)
    end
    for row in read174("E179")
        row.D==20 && row.fine==1 && row.e in (200,400) || continue
        a=only(x for x in read174("E182") if x.K==0 && x.account==row.account && x.e==x.peak==row.e)
        @test (a.feedback,a.ban,a.skipDown,a.skipUp)==(row.best,row.avoid,row.skipDown,row.skipUp)
    end
    check(m,l)=[k for k in 0:64 if fb[(k,"P",200,200,m)].must & l !=0]
    @test check("oneAvoid",4)==[0:28;36;45:51]
    @test check("no128",4)==[0:36;45:51]
    @test [k for k in 0:64 if lookup[("ind",k,"P",200,200,"no128")].must>0]==[0:36;49:51]
    for x in read174("E185")
        if x.kind=="ind" && x.side==1 && x.mode=="recover"
            @test x.minVsHold==6*(30-cld(x.K,4)-fld(60x.K,128))
        end
    end
end
function match180(file,body)
    replace(read(joinpath(@__DIR__,"../results/"*file),String),"\r"=>"")==body
end
@testset "Rebuild results in memory" begin
    for (file,fn) in (("E180.csv",batch180),("E181.csv",batch181),("E182.csv",batch182),
        ("E183.csv",batch183),("E184.csv",batch184),("E185.csv",batch185),("E186.csv",batch186),
        ("retiming180.svg",figures180))
        @test match180(file,fn())
    end
end
