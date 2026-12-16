using Test
include("../experiments/E177.jl")
include("../experiments/E179.jl")
include("../experiments/figures174.jl")
function same174(name,value)
    s=read(joinpath(@__DIR__,"../results/"*name),String)
    replace(s,"\r"=>"")==value
end
# Direct replay without cash summaries or removing any marks.
function replay174(q,s,a)
    z,e,m=a
    y=low=e
    peak=m
    dd=(m-e)//m
    old=0
    fees=0
    for i in 1:6
        x=i==6 ? 0 : q[i]
        fees+=abs(x-old)
        y-=abs(x-old)
        old=x
        for j in 0:(i==6 ? 0 : 256)
            t=256*(i-1)+j
            j>0 && (y+=x*(s.p[t+1]-s.p[t]))
            low=min(low,y)
            peak=max(peak,y)
            dd=max(dd,(peak-y)//peak)
        end
    end
    ok=z==:U || (z==:R ? low>=160 : dd<=1//5)
    (ok ? y-e : -bad174,y-e,dd,max(0,200-low),fees)
end
@testset "Full marks, causal groups and permissions" begin
    c=cases174()
    for name in ("wave","seed1","seed2","seed3","bounce","fail","grid42"),s in c[name][1:1],
        a in accounts174[[1,2,3,8,9]],i in (1,204,624,1250,2846,3125)
        q=plans174[i]
        x=result174(q,turns174(s.p),a)
        @test (x.g,x.raw,x.dd,x.loss,x.fee)==replay174(q,s,a)
    end
    h=histories174(c["fork"],0)
    @test h[1,1:3]==h[2,1:3]
    @test h[1,4]!=h[2,4] && h[1,3]!=h[3,3]
    @test all(==(1),histories174(c["news"],0)[:,1:3])
    @test length(unique(histories174(c["news"],1)[:,3]))==4
    @test length(unique(histories174(c["news"],2)[:,3]))==2
    for s in ("news","late"),k in 1:2:7
        @test all(t->c[s][k].p[t]!=c[s][k+1].p[t],(769,1025,1281))
    end
    @test !mask174((2,0,2,2,2),[0,20,24,20,22])[6]
    @test mask174((2,0,2,0,2),[0,18,4,24,8])[6]
    @test !mask174((2,0,0,2,2),[0,18,-14,-18,8])[6]
    for s in (c["bounce"][1],c["wave"][1],c["dip"][1])
        flags=map(q->mask174(q,s.p[1:256:end]),plans174)
        @test all(x->x[4]==(x[2] && x[3]) && (!x[4] || x[5]) && (!x[5] || x[6]) && (!x[5] || x[11]),flags)
    end
end
@testset "Exact feedback, thresholds and capital" begin
    d=read174("E174")
    tab=Dict((x.case,x.update,x.account,x.e,x.m,x.mode)=>x for x in d)
    @test length(d)==length(tab)
    for x in d
        getrow(mode,z=x.account,e=x.e,m=x.m,u=x.update)=tab[(x.case,u,z,e,m,mode)]
        @assert x.fixed<=x.value<=x.oracle && x.value<=getrow("U").value
        @assert (x.opt & x.near99)==x.opt && (x.near99 & x.near95)==x.near99
        @assert x.account!="P" || (5x.ddN<=x.ddD && (5x.fddN<=x.fddD)==(x.safe==1))
        @assert x.account!="R" || (x.loss<=40 && (x.floss<=40)==(x.safe==1))
        @assert x.e!=10000 || x.value==getrow(x.mode,"U",200,200).value
        @assert x.e!=x.m || (x.start>=0 && x.start<=x.e-200)==(x.value>=80)
        @assert x.update==0 || x.value>=getrow(x.mode,x.account,x.e,x.m,0).value
        @assert x.update!=1 || x.value>=getrow(x.mode,x.account,x.e,x.m,2).value
        @assert getrow("D").value<=getrow("E").value<=getrow("F").value
        @assert getrow("D").value<=min(getrow("B").value,getrow("C").value)
    end
    @test [tab[("news",u,"P",200,200,"F")].value for u in (0,2,1)]==[52,52,148]
    @test [tab[("grid01",0,z,200,200,"F")].start for z in ("P","R")]==[20,4]
    @test [tab[("pair",0,"U",200,200,"F")][k] for k in (:fixed,:value,:oracle)]==[64,92,116]
    @test [tab[("wave",0,"U",200,200,m)].value for m in ("A","B","C","D","E","F","U")]==[240,336,300,248,248,284,400]
end
@testset "All-policy necessity via independent prefix enumeration" begin
    d=read174("E178")
    for z in (:P,:R),e in (200,400)
        g=filter(x->x.p==40 && x.depth==32 && x.up==4 && x.e==x.m==e && x.account==String(z) && x.ban=="no128",d)
        x=first(g)
        @test study179(z,20,e,false)==(x.best,x.restricted,x.skipDown,x.skipUp,x.fixed,x.fixedBan)
        # All pairs of suffixes with a common observed prefix, counted literally.
        counts=zeros(Int,3,3)
        for t in 1:25
            ids=125t-124:125t
            vals=[trial179((q[1],q[2],q[2],q[3:end]...),u,z,20,e) for q in plans174[ids],u in (-32,4)]
            need=[q[1]>q[2]<q[3] for q in plans174[ids]]
            for i in 1:125,j in 1:125,k in 1:3
                min(vals[i,1],vals[j,2])<g[k].target && continue
                counts[k,1]+=1
                counts[k,2]+=!need[i] && !need[j]
                counts[k,3]+=need[i] && need[j]
            end
        end
        @test counts==[y[k] for y in g,k in (:total,:avoidBoth,:useBoth)]
    end
    @test study179(:P,20,200,true)==(640,476,476,536,620,476)
    @test study179(:P,20,400,true)==(648,536,536,648,632,536)
    @test study179(:P,20,968,false)[1:2]==(656,656)
end
@testset "Rebuild synthetic output in memory" begin
    for (n,f) in (("E174.csv",batch174),("E175.csv",batch175),("E176.csv",batch176),("E177.csv",batch177),("E178.csv",batch178),("E179.csv",batch179))
        @test same174(n,f())
    end
    @test same174("dynamic174.svg",figure174())
end
@testset "Reported values and strict witnesses" begin
    report=read(joinpath(@__DIR__,"../REPORT_PHASE4_DYNAMIC.md"),String)
    proof=read(joinpath(@__DIR__,"../PHASE4_DYNAMIC_PROOFS.md"),String)
    hasrow(v)=occursin("|"*join(v,"|")*"|",report)
    d=read174("E174")
    value(s,m)=only(x.value for x in d if x.mode==m && x.case==s && x.account=="U" && x.update==0)
    for s in ("slow","trend","fast","dip","wave","local","same","opposite","piece","cross","pair","fork","wrong","seed2")
        vals=[value(s,string(m)) for m in modes174[1:7]]
        @test hasrow((vals...,last(vals)-first(vals)))
    end
    for l in 0:2
        @test hasrow([join((value("grid$k$l","A"),value("grid$k$l","F"))," / ") for k in 0:4])
    end
    for x in read174("E176")
        x.mode=="D" || continue
        @test x.optMin==x.optMax==x.greedy
    end
    for (a,b,c) in ((8,2,8),(8,2,2))
        @test [pay178((a,b,c,8,8),40,u,(:P,200,200)) for u in (-32,4)]==
            (c==8 ? [836,620] : [476,476])
    end
    @test occursin("V=620",proof) && occursin("281/281",report)
    for (s,u) in (("P",(46,47,281)),("R",(1,1,112)))
        rows=filter(x->x.p==40 && x.depth==32 && x.up==4 && x.e==x.m==200 &&
            x.account==s && x.ban=="no128",read174("E178"))
        @test Tuple(x.total for x in rows)==u
        @test all(x->(x.total==x.useBoth)==(s=="P"),rows)
    end
end
