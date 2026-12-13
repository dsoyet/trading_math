include("tables.jl")
module Audit
include("E012.jl")
include("../src/principles.jl")
function audit(rows)
    vals=Dict{Tuple{String,String,Symbol,Bool},Tuple{Float64,String}}()
    for (a,retry) in rows
        isfinite(a.lo) || continue
        g,i=parse.(Int,split(a.id,'-')[2:3])
        r=d011(g,i)
        k=a.profile=="D3" ? 0 : 3
        h=a.profile=="D3" ? Rules(discrete=true,fee=.25) : a.profile=="D1" ?
          Rules(discrete=true,cap=.5,hold=2,dd=.1,no3=true) : Rules(discrete=true,hold=5,entries=3,active=31)
        prefix=retry==2 ? "E029-strong" : retry==1 ? "E029-retry" : "E029"
        name="$prefix-$(a.id)-$(a.profile)-$(a.rule)-$(Bool(a.yes)).bin"
        q=read!(joinpath(dest,name),zeros(63))
        chk=replay(r[4-k:66+k],k,q,h,-k:k)
        @assert chk.violation<1e-7 && abs(chk.lo-a.lo)<1e-7 && observed(r[3:66],q,Symbol(a.rule))==a.yes
        for rule in principles
            key=(a.id,a.profile,rule,observed(r[3:66],q,rule))
            if get(vals,key,(-Inf,""))[1]<chk.lo
                vals[key]=(chk.lo,name)
            end
        end
    end
    vals
end
end
function summary29()
    rows=[(r,0) for g=1:3 for d in ("D1","D2","D3") for r in table("E029-$g-$d.csv")]
    @assert length(rows)==432
    for g=1:3
        isfile(joinpath(phase,"E029-retry-$g.csv")) || continue
        append!(rows,[(r,1) for r in table("E029-retry-$g.csv")])
    end
    isfile(joinpath(phase,"E029-strong-1.csv")) && append!(rows,[(r,2) for r in table("E029-strong-1.csv")])
    base=Dict((x.id,x.variant)=>x for file in ("E012.csv","E012-retry.csv") for x in table(file) if x.status=="OPTIMAL")
    vals=Audit.audit(rows)
    result=NamedTuple[]
    for ((id,d,rule),pairs) in grouped(x->(x[1].id,x[1].profile,x[1].rule),rows)
        v=base[id,d]
        @assert v.lo>0 && v.gap<1e-6
        function side(y)
            p=[a for (a,_) in pairs if a.yes==y]
            lo,file=get(vals,(id,d,Symbol(rule),y),(-Inf,"none"))
            hi=min(max(v.lo,v.hi),minimum(a.hi for a in p))
            @assert lo<=hi+1e-6
            lo,hi,file
        end
        yl,yh,yq=side(true)
        nl,nh,nq=side(false)
        @assert max(yh,nh)>=v.lo-1e-6
        nh<v.lo-1e-6 && (yl=max(yl,v.lo))
        yh<v.lo-1e-6 && (nl=max(nl,v.lo))
        code(a)=nh<a*v.lo-1e-6 ? "yesOnly" : yh<a*v.lo-1e-6 ? "noOnly" :
                min(yl,nl)>=a*max(v.lo,v.hi)-1e-6 ? "both" : "unresolved"
        push!(result,(;id,d,rule,V=v.lo,yl,yh,nl,nh,yq,nq,costLo=max(0.,1-yh/v.lo),
            costHi=max(0.,1-yl/max(v.lo,v.hi)),exact=code(1.),a999=code(.999),a99=code(.99),a95=code(.95),a90=code(.9)))
    end
    writetable("E029-bounds.csv",result)
    gs=NamedTuple[]
    for ((d,rule),g) in grouped(r->(r.d,r.rule),result), a in (:exact,:a999,:a99,:a95,:a90)
        f(s)=count(r->getproperty(r,a)==s,g)
        push!(gs,(;d,rule,a,yesOnly=f("yesOnly"),noOnly=f("noOnly"),both=f("both"),unresolved=f("unresolved"),
            costLo=mean(r.costLo for r in g),costHi=mean(r.costHi for r in g)))
        a==:a99 && println(join(values(last(gs)), " "))
    end
    writetable("summary029.csv",gs)
end
summary29()
