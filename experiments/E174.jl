include("dynamic174.jl")
struct Node174
    ids::Vector{Int}
    kids::Vector{Node174}
end
function tree174(h,ids=collect(axes(h,1)),i=1)
    i==6 && return Node174(ids,Node174[])
    keys=unique(h[ids,i])
    Node174(ids,[tree174(h,[j for j in ids if h[j,i]==k],i+1) for k in keys])
end
const none174=Outcome174(-bad174,-bad174,0,0//1,0,0,bad174)
const top174=Outcome174(bad174,bad174,0,0//1,0,0,0)
function join174(x,y)
    Outcome174(min(x.g,y.g),min(x.raw,y.raw),max(x.loss,y.loss),max(x.dd,y.dd),
        max(x.exposure,y.exposure),max(x.fee,y.fee),max(x.capital,y.capital))
end
function better174(x,y)
    (x.g,-x.fee,-x.exposure,-x.loss)>(y.g,-y.fee,-y.exposure,-y.loss)
end
function select174(x,y)
    a=better174(y,x) ? y : x
    Outcome174(a.g,a.raw,a.loss,a.dd,a.exposure,a.fee,min(x.capital,y.capital))
end
function leaf174(node,j,k,pay,flags)
    v=top174
    for s in node.ids
        flags[j,s][k] || return none174
        v=join174(v,pay[j,s])
    end
    v
end
function policy174(node,j,n,k,pay,flags)
    n==1 && return leaf174(node,j,k,pay,flags)
    value=top174
    step=div(n,5)
    for child in node.kids
        best=none174
        for x in 0:4
            best=select174(best,policy174(child,j+x*step,step,k,pay,flags))
        end
        value=join174(value,best)
    end
    value
end
function study174(name,scenes,update=0;accounts=accounts174)
    h=histories174(scenes,update)
    tree=tree174(h)
    @assert length(tree.kids)==1
    blocks=map(s->turns174(s.p),scenes)
    flags=[mask174(q,s.p[1:256:end]) for q in plans174,s in scenes]
    io=IOBuffer()
    for a in accounts
        pay=[result174(q,b,a) for q in plans174,b in blocks]
        first=Node174([1],Node174[])
        for (k,mode) in enumerate(modes174)
            fixed=nominal=none174
            f=j=1
            future=fill(-bad174,length(scenes))
            for i in eachindex(plans174)
                w=leaf174(first,i,k,pay,flags)
                better174(w,nominal) && (nominal=w;f=i)
                v=leaf174(tree,i,k,pay,flags)
                better174(v,fixed) && (fixed=v;j=i)
                for l in eachindex(future)
                    flags[i,l][k] && (future[l]=max(future[l],pay[i,l].g))
                end
            end
            frozen=reduce(join174,view(pay,f,:))
            legal=all(t->t[k],view(flags,f,:))
            root=[policy174(only(tree.kids),1+625u,625,k,pay,flags) for u in 0:4]
            x=reduce(select174,root)
            upper=minimum(future)
            @assert 0<=fixed.g<=x.g<=upper
            starts(t)=sum(1<<(v-1) for v in 1:5 if 100root[v].g>=t*x.g)
            fmt(v)=v==bad174 ? -1 : v
            fields=(name,update,length(scenes),a...,mode,nominal.g,f,frozen.raw,Int(legal),Int(frozen.g>=-bad174+1),
                frozen.loss,numerator(frozen.dd),denominator(frozen.dd),frozen.exposure,frozen.fee,
                fixed.g,j,x.g,upper,x.loss,numerator(x.dd),denominator(x.dd),x.exposure,x.fee,
                fmt(x.capital),starts(100),starts(99),starts(95),ntuple(i->root[i].g,5)...)
            println(io,join(fields,","))
        end
    end
    String(take!(io))
end
const header174="case,update,n,account,e,m,mode,nominal,f,frozen,legal,safe,floss,fddN,fddD,fexposure,ffee,fixed,j,value,oracle,loss,ddN,ddD,exposure,fee,start,opt,near99,near95,q0,q2,q4,q6,q8"
function batch174()
    cases=cases174()
    jobs=[(s,u) for s in sort(collect(keys(cases))) for u in (0,1,2) if u==0 || s in ("late","news")]
    rows=fill("",length(jobs))
    Threads.@threads for i in eachindex(jobs)
        s,u=jobs[i]
        rows[i]=study174(s,cases[s],u)
    end
    header174*"\n"*join(rows)
end
if abspath(PROGRAM_FILE)==@__FILE__
    write(joinpath(@__DIR__,"../results/E174.csv"),batch174())
end
