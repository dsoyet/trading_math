include("phase3.jl")
include("read3.jl")
include("../src/ticketclock.jl")
include("../src/ticketaccount.jl")
function d050(i,side)
    z=randn(Xoshiro(5010000+i),18)
    for t=2:18
        z[t]=.6z[t-1]+.8z[t]
    end
    x=round.(Int,3z)
    x[2:2:end].*=side
    x
end
function case78(i,side)
    x=d050(i,side)
    B=accountbook(x,:joint)
    C=accountbook(x,:independent)
    filter!(o->o.t.b-o.t.a>=3,B.items)
    @assert length(B.items)==length(C.items)
    ts=[o.t for o in C.items]
    # half units for earnings and 1/20 currency for reserve
    function cash(o,j)
        s=cumsum([-1;2o.side*x[o.a+j:o.b+j-1];-1])
        pk=accumulate(max,[0;s])[2:end]
        (;l=s[end],u=minimum(s),h=minimum(10s-9pk),f=10s[end]-9pk[end])
    end
    A=[ntuple(j->cash(o,j),3) for o in ts]
    function move(state,a)
        e,s,ok=state
        (e+a.l,min(s+10a.l,e+a.f),ok && s+10a.u>=0 && e+a.h>=0)
    end
    records=Tuple{Int,NTuple{6,Int},String}[]
    next=[[k for k in eachindex(ts) if ts[k].a>=a] for a=0:18]
    plan=Ticket[]
    function visit(t,states,net,dur)
        v=minimum(states[j][1] for j=1:3)-50
        w=states[4][1]-50
        u=states[5][1]-50
        vals=(v,w,u,all(states[j][3] for j=1:3) ? v : -10000,states[4][3] ? w : -10000,states[5][3] ? u : -10000)
        @assert v>=w>=u && vals[4]>=vals[5]>=vals[6]
        tag=isempty(plan) ? 0 : 1+4*(sign(net)+1)+2*(dur>=8)+(length(plan)>1)
        push!(records,(tag,vals,isempty(plan) ? "empty" : ticketword(plan)))
        for k in next[t+1]
            o=ts[k]
            @assert (B.items[k].t.a,B.items[k].t.b,B.items[k].t.side)==(o.a,o.b,o.side)
            ns=ntuple(j->move(states[j],j<=3 ? A[k][j] : j==4 ? B.items[k] : C.items[k]),5)
            push!(plan,o)
            visit(o.b+2,ns,net+o.side*(o.b-o.a),dur+o.b-o.a)
            pop!(plan)
        end
    end
    visit(0,ntuple(_->(50,50,true),5),0,0)
    result=NamedTuple[]
    for risk=0:1
        s=3risk
        best=ntuple(j->maximum(w[2][s+j] for w in records),3)
        for (j,book) in enumerate((B,C))
            @assert accountvalue(book,2risk,16).best==best[j+1]
        end
        tags=sort(unique(first.(records)))
        cls=[ntuple(j->maximum(z[2][s+j] for z in records if z[1]==a),3) for a in tags]
        ab=count(w->w[2][s+1]==best[1] && w[2][s+2]==best[2],records)
        bc=count(w->w[2][s+2]==best[2] && w[2][s+3]==best[3],records)
        good=minimum(best)>0
        ratios(a)=minimum(a[j]//best[j] for j=1:3)
        rt=good ? maximum(ratios,cls) : missing
        if good
            r,k=findmax(z->ratios(z[2][s+1:s+3]),records)
            @assert best[3]//best[1]<=r<=rt<=1
            word=records[k][3]
        else
            r=missing
            word="none"
        end
        push!(result,(;i,side,risk,A=best[1],B=best[2],C=best[3],ab,bc,r,rt,word,classes=join((join((t,vals...),':') for (t,vals) in zip(tags,cls)),'|')))
    end
    result
end
function run78()
    rows=NamedTuple[]
    for i=1:64,side in (-1,1)
        now()<limit3 || return
        append!(rows,case78(i,side))
    end
    write3("E078.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && run78()
