include("E058.jl")
rat58(s)=//(parse.(Int,split(s,"//"))...)
function audit58(r)
    x=d036(r.i,r.side)
    @assert hash3(Float64.(x))==r.sha && r.sec>=0
    E=timing(1,Symbol(r.kind))
    @assert r.unit==(r.goal=="avg" ? length(E) : 1)
    if r.V==0
        @assert r.positive==r.count==0 && isempty(r.plans)
        return
    end
    @assert r.allplans>=r.positive>=r.count>0
    stats=map(split(r.plans,';')) do w
        orders=Ticket[]
        val=0
        for s in split(w,'|')
            a,b,d=parse.(Int,split(s,':'))
            @assert 0<=a<b<=24 && abs(d)==1 && all(a+u<b+v for (u,v) in E)
            if !isempty(orders)
                @assert all(orders[end].b+v<=a+u for (_,v) in E for (u,_) in E)
            end
            nominal=d*sum(x[a+2:b+1])-1
            y=[d*sum(x[a+u+2:b+v+1])-1 for (u,v) in E]
            val+=r.goal=="nominal" ? nominal : r.goal=="worst" ? minimum(y) : sum(y)
            push!(orders,Ticket(a,b,d,0.,0.,0.,nominal))
        end
        @assert r.h*r.V<=1000val<=1000r.V
        ticketstat(x,1,orders)
    end
    for (j,f) in enumerate(ticketfeatures)
        s=r[f]
        if ismissing(s)
            @assert all(v->ismissing(v[j]),stats)
            continue
        end
        cnt,l,h,a,b=split(s,':')
        @assert 1<=parse(Int,cnt)<=r.count
        @assert stats[parse(Int,a)][j]==rat58(l)<=rat58(h)==stats[parse(Int,b)][j]
        @assert all(v->ismissing(v[j]) || rat58(l)<=v[j]<=rat58(h),stats)
    end
    @assert r.h<1000 || r.goal=="avg" || ismissing(r.payoff)
    nothing
end
function summary58()
    rows=rows3("E058.csv")
    @assert length(rows)==length(Set((r.i,r.side,r.kind,r.goal,r.h) for r in rows))==4320
    foreach(audit58,rows)
    results=NamedTuple[]
    for ((batch,side,kind,goal,h),rs) in groups3(r->(r.i<=12 ? 1 : 2,r.side,r.kind,r.goal,r.h),rows)
        @assert length(rs)==12
        positive=filter(r->r.V>0,rs)
        function pair(f)
            u=[split(r[f],':') for r in positive if !ismissing(r[f])]
            isempty(u) && return "missing"
            join((length(u),mean(w->Float64(rat58(w[2])),u),mean(w->Float64(rat58(w[3])),u)),':')
        end
        feat=NamedTuple{ticketfeatures}(map(pair,ticketfeatures))
        push!(results,(;batch,side,kind,goal,h,npos=length(positive),value=mean(r->r.V/r.unit,rs),
            pplus=mean(r->r.positive/r.allplans,rs),hits=mean(r->r.count/r.allplans,rs),
            more=count(r->r.count>1,rs),feat...))
    end
    results
end
abspath(PROGRAM_FILE)==(@__FILE__) && write3("summary058.csv",summary58())
