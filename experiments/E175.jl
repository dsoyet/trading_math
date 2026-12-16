include("E174.jl")
# Conditional continuation with a committed prefix in a single observable history.
function actions175(scenes,prefix,k,a,update=0)
    h=histories174(scenes,update)
    t=length(prefix)+1
    @assert all(==(h[1,t]),h[:,t])
    tree=tree174(h,collect(axes(h,1)),t)
    blocks=map(s->turns174(s.p),scenes)
    n=5^(5-t)
    plans=filter(q->q[1:t-1]==prefix,plans174)
    flags=[mask174(q,s.p[1:256:end]) for q in plans,s in scenes]
    pay=[result174(q,b,a) for q in plans,b in blocks]
    [policy174(only(tree.kids),1+u*n,n,k,pay,flags).g for u in 0:4]
end
function batch175()
    c=cases174()
    io=IOBuffer()
    println(io,"case,mode,account,e,m,history,nowPrice,flatValue,q0,q2,q4,q6,q8")
    for (s,prefix) in (("pair",(2,)),("fork",(2,)),("rally",(2,)),("bounce",(2,)),
        ("bounce",(2,0)),("fail",(2,0)),("fork",(2,0)),("wave",(0,2,6)),("dip",(2,)))
        scenes=filter(x->x.p[1:256length(prefix)+1]==c[s][1].p[1:256length(prefix)+1],c[s])
        for mode in (:E,:F,:U,:V),a in accounts174[1:5]
            t=length(prefix)
            k=findfirst(==(mode),modes174)
            v=actions175(scenes,prefix,k,a)
            # Immediate liquidation, then flat even if restoration would be possible.
            q=(prefix...,ntuple(_->0,5-t)...)
            flat=result174(q,turns174(scenes[1].p),a).g
            println(io,join((s,mode,a...,join(prefix,"-"),scenes[1].p[1+256t],flat,v...),","))
        end
    end
    String(take!(io))
end
function batch176()
    io=IOBuffer()
    println(io,"arrival,mode,potential,clock,greedy,optMin,optMax,value,plan")
    for t in 1:4
        y=ntuple(i->i<=t+1 ? -div(12*(i-1),t) : -12+div(36*(i-1-t),5-t),6)
        s=scene174(y)
        p=s.p[1:256:end]
        blocks=turns174(s.p)
        cp,ct=caps174(-12,t+1)
        for (k,mode) in enumerate(modes174[1:7])
            feasible=[j for (j,q) in enumerate(plans174) if mask174(q,p)[k]]
            net=[result174(plans174[j],blocks,accounts174[1]).g for j in feasible]
            ids=feasible[net.==maximum(net)]
            limits=extrema(plans174[j][t+1] for j in ids)
            println(io,join((256t,mode,cp,ct,min(cp,ct),limits...,maximum(net),join(plans174[first(ids)],"-")),","))
        end
    end
    String(take!(io))
end
if abspath(PROGRAM_FILE)==@__FILE__
    write(joinpath(@__DIR__,"../results/E175.csv"),batch175())
    write(joinpath(@__DIR__,"../results/E176.csv"),batch176())
end
