include("E080.jl")
prof80(z)=parse.(Int,split(z.p950,':'))
function summary80()
    raw=rows3("E080.csv")
    @assert length(raw)==8192
    ref=Dict((r.i,r.side,r.risk)=>r for r in rows3("E078.csv"))
    rows=NamedTuple[]
    for ((i,side,kind,pct),rr) in groups3(z->(z.i,z.side,z.kind,z.pct),raw)
        @assert [r.mask for r in rr]==0:15
        x=d050(i,side)
        for r in rr
            @assert r.status=="EXACT" && r.lower==r.upper>=0 && r.nonempty>=r.positive>=0
            @assert (r.lower>0)==(r.positive>0)
            plan=r.word=="empty" ? Ticket[] : [Ticket(parse.(Int,split(s,':'))...,0,0,0,0) for s in split(r.word,'|')]
            @assert all(o->0<=o.a<=o.b-3<=13 && abs(o.side)==1,plan)
            m,v,d=brute80(x,Symbol(kind),plan)
            need=pct==1 && r.mask&2!=0 ? r.mask+14 : r.mask
            @assert m&need==need && v==r.lower
            if v>0
                ps=[parse.(Int,split(s,':')) for s in (r.p900,r.p950,r.p990,r.p999,r.p1000)]
                @assert issorted(first.(ps);rev=true) && 1<=ps[end][1]<=ps[1][1]<=r.positive
                ls=[o.b-o.a for o in plan]
                obs=(length(ls),sum(ls),maximum(ls),sum(o.side*(o.b-o.a) for o in plan),d)
                @assert all(p[2j]<=obs[j]<=p[2j+1] for p in ps for j=1:5)
            else
                @assert all(==("NA"),(r.p900,r.p950,r.p990,r.p999,r.p1000))
            end
            for bit in (1,2,4,8)
                r.mask&bit==0 || continue
                q=rr[r.mask+bit+1]
                @assert q.lower<=v && q.nonempty<=r.nonempty && q.positive<=r.positive
                @assert ismissing(r.fixed) || q.fixed<=r.fixed
                if bit==4
                    @assert (v>0)==(q.lower>0) && (r.nonempty>0)==(q.nonempty>0)
                end
            end
        end
        V=[r.lower for r in rr]
        for risk=0:pct
            z=ref[i,side,risk]
            @assert V[1+2risk]==(kind=="joint" ? z.B : z.C)
        end
        mob(k)=sum((-1)^count_ones(k⊻j)*(V[1]-V[j+1]) for j=0:k if j&k==j)
        q=last(rr)
        push!(rows,(;i,side,kind,pct,base=V[1],all4=V[16],flat=Int(q.nonempty==0),
             zero=Int(q.nonempty>0 && q.lower==0),cool=V[12]-V[16],hold=V[8]-V[16],
             lev=V[15]-V[16],draw=V[14]-V[16],h4=mob(15),
             residual=mob(15)+sum(mob(k) for k in (7,11,13,14)),
             hidden=Int(V[16]==V[1]>0 && prof80(q)[1]<prof80(first(rr))[1]),
             multi=Int(q.lower>0 && prof80(q)[2]>=2),survive=ismissing(q.fixed) ? 0 : Int(q.fixed>0)))
    end
    write3("E080-summary.csv",rows)
    for (k,g) in groups3(r->(r.kind,r.pct,r.i>32),rows)
        println(k," ",[sum(f,g) for f in (r->r.base,r->r.all4,r->r.flat,r->r.zero,r->r.multi,r->r.survive,
             r->r.hidden,r->r.cool>0,r->r.hold>0,r->r.lev>0,r->r.draw>0,r->r.h4<0,r->r.h4>0,r->r.residual<0,r->r.residual>0)])
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && summary80()
