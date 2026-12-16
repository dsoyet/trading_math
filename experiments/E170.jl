isdefined(@__MODULE__,:feedback164) || include("E164.jl")
const gaps170=(0,128,256,384,512,768,1024)
const ac170=((:U,200,200),(:R,200,200),(:P,200,200),(:R,100000,100000),(:P,100000,100000),(:R,200,240),(:P,200,240),(:R,400,400),(:P,400,400))
function meta170(b,r)
    p=[0;cumsum(r)]
    map(b.plans) do q
        start=last=-1
        dt=dp=100000
        h=0
        for j in q
            j==1 && break
            t,_,x,y=b.arcs[j]
            t*=128
            if x==0
                start>=0 && (h=-1; break)
                start=last=t
            elseif y==0
                h=t-start
            elseif abs(y)>abs(x)
                dt=min(dt,t-last)
                dp=min(dp,abs(p[257+t]-p[257+last]))
                last=t
            end
        end
        (h,dt,dp)
    end
end
function group170(b,m,h,mode,cap,dt,dp)
    [j for j in eachindex(m) if (j==1 || m[j][1]==h) && m[j][2]>=dt &&
        m[j][3]>=dp && allowed163(mode,cap,b.tags[j])]
end
function best170(ids,s,a)
    best=1
    for j in ids
        rank163(s[j])>rank163(s[best]) && good163(s[j],a) && (best=j)
    end
    best
end
function near170(ids,s,a,n)
    [j for j in ids if 100*s[j].g>=n && good163(s[j],a)]
end
function stress170(ids,s,a)
    lo=NA163
    hi=-NA163
    n=0
    for j in ids
        lo=min(lo,s[j].g)
        hi=max(hi,s[j].g)
        n+=good163(s[j],a)
    end
    (length(ids),n,lo,hi)
end
const header170="path,H,kind,K,account,e,m,mode,cap,dt,dp,target,base,f,now,j,frozen,safe,loss,floss,ddN,ddD,fddN,fddD,start,n100,n99,n95,b100,s100,l100,u100,b99,s99,l99,u99,b95,s95,l95,u95"
function study170(i)
    r=path163(i)
    ext=long166(i)
    b=book163(r)
    m=meta170(b,r)
    bands=bands163(r,b)
    base=local163(b,menus163(bands,0),:ind)
    io=IOBuffer()
    total=fill(inf163,length(base))
    function visit(kind,k,s)
        cache=Dict{NTuple{3,Int},Tuple{Int,Int}}()
        for h in (512,1024)
            goal=max(1,cld(maximum(j->base[j].g,group170(b,m,h,:A,4,0,0)),2))
            for (ai,a) in enumerate(ac170)
                z,e,peak=a
                ai>1 && !(k==0 || k==64 || (kind==:joint && k==256)) && continue
                function risk(j)
                    get!(cache,(j,e,peak)) do
                        actual163(kind==:joint ? ext : r,b,j,kind,k,a,s[j],bands)
                    end
                end
                for mode in (:A,:B,:C,:D,:E,:Z),cap in (4,2,6),dt in gaps170,dp in (0,32)
                    dt>h && continue
                    mode in (:A,:B) && (dt+dp!=0 || cap!=4) && continue
                    cap!=4 && (ai>1 || dp>0 || mode==:Z || k ∉ (0,64,256)) && continue
                    dp>0 && (dt ∉ (0,256) || k ∉ (0,64,256)) && continue
                    ids=group170(b,m,h,mode,cap,dt,dp)
                    f=best170(ids,base,a)
                    j=best170(ids,s,a)
                    x,y=s[j],s[f]
                    start=minimum((need163(s[l],z) for l in ids if s[l].g>=goal);init=NA163)
                    n=map(t->count(l->100*s[l].g>=t*x.g && good163(s[l],a),ids),(100,99,95))
                    v=map(t->stress170(near170(ids,base,a,t*base[f].g),s,a),(100,99,95))
                    w=risk(j)
                    wf=risk(f)
                    @assert z!=:P || (5w[1]<=w[2] && good163(y,a)==(5wf[1]<=wf[2]))
                    println(io,join((i,h,kind,k,a...,mode,cap,dt,dp,goal,base[f].g,f,x.g,j,y.g,
                        Int(good163(y,a)),max(0,200-e-x.a),max(0,200-e-y.a),w...,wf...,
                        start==NA163 ? -1 : start,n...,v[1]...,v[2]...,v[3]...),","))
                end
            end
        end
    end
    lo=0
    for k in (0,32,64,128,256,512,1024)
        joint163!(total,ext,b,lo,k,2048)
        visit(:joint,k,total)
        lo=k+1
        if k in (32,64)
            for kind in (:ind,:mix)
                visit(kind,k,local163(b,menus163(bands,k),kind))
            end
        end
    end
    String(take!(io))
end
# Longest joint radius for a pathwise common positive target. Scan until first failure.
function radius170(i)
    r=path163(i)
    p=[0;cumsum(long166(i))]
    b=book163(r)
    m=meta170(b,r)
    base=local163(b,menus163(bands163(r,b),0),:ind)
    io=IOBuffer()
    function gain(q,d)
        v=0
        for j in q
            j==1 && break
            t,_,x,y=b.arcs[j]
            v+=(x-y)*p[2049+128t+d]-abs(y-x)
        end
        v
    end
    for h in (512,1024)
        a=ac170[1]
        ids=group170(b,m,h,:A,4,0,0)
        goal=max(1,cld(maximum(j->base[j].g,ids),2))
        rad=fill(-1,length(base))
        for j in ids
            @assert gain(b.plans[j],0)==base[j].g
            for d in 0:2048
                min(gain(b.plans[j],d),gain(b.plans[j],-d))<goal && break
                rad[j]=d
            end
        end
        for mode in (:A,:B,:C,:D,:E),dt in gaps170
            (dt>h || mode in (:A,:B) && dt>0) && continue
            g=group170(b,m,h,mode,4,dt,0)
            f=best170(g,base,a)
            opt=near170(g,base,a,100*base[f].g)
            println(io,join((i,h,mode,dt,goal,maximum(rad[g]),rad[f],extrema(rad[opt])...),","))
        end
    end
    String(take!(io))
end
function batch170(f,file,head,n=24)
    rows=fill("",n)
    Threads.@threads for i in 1:n
        rows[i]=f(i)
    end
    write(joinpath(@__DIR__,"../results/"*file*".csv"),head*"\n"*join(rows))
end
if abspath(PROGRAM_FILE)==@__FILE__
    batch170(radius170,"E172","path,H,mode,dt,target,now,frozen,lo,hi")
    batch170(study170,"E170",header170)
end
