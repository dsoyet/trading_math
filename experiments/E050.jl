include("phase3.jl")
include("read3.jl")
include("../src/solve.jl")
include("../src/cost.jl")
include("../src/errorgraph.jl")
function mass50(q)
    d=diff([0.;q;0.])
    idx=findall(!iszero,d)
    v,w=0.,0.
    for (a,b) in zip(idx,Iterators.drop(idx,1))
        h=b-a<=2 && d[a]*d[b]<0 ? min(abs(d[a]),abs(d[b])) : 0.
        v,w=w,max(w,v+h)
    end
    w
end
function run50()
    dirs=[collect(q) for q in Iterators.product(ntuple(_->-1.:.5:1.,3)...)]
    grid=map(q->all(isinteger,q),dirs)
    rows=NamedTuple[]
    for (i,r) in enumerate(Iterators.product(ntuple(_->-1.:1.,5)...))
        now()<limit3 || return
        x=collect(r)
        p=cumsum([0.;x])
        for speed in 0:2
            G=clocks(x,1;speed)
            clocks50=[collect(f).+(1:4) for f in Iterators.product(ntuple(_->0:2,4)...) if all(z->z>=-1 && abs(z)<=speed,diff(collect(f)))]
            values=[minimum(dot(q,diff(p[f])) for f in clocks50) for q in dirs]
            @assert values==[graphfloor(G,q) for q in dirs]
            for c in (0.,.25)
                a=graphlp(G,c)
                scores=values.-c.*turn.(dirs)
                B=bands(x,1,c)
                v=bandprice(B).v
                y=bandpath(B)
                @assert bandfloor(B,y.q)==v==y.v
                @assert abs(minimum(dot(a.q,diff(p[f])) for f in clocks50)-c*turn(a.q)-a.lo)<1e-7
                more=0
                if speed==2
                    @assert v==maximum(scores[grid]) && abs(v-a.lo)<1e-7
                    for (q,z) in zip(dirs,scores)
                        @assert v-z>=2c*mass50(q)
                        if z==v && z>bandfloor(B,q)
                            @assert c==0
                            more+=1
                        end
                    end
                    @assert c==0 || abs(bandfloor(B,a.q)-v)<1e-7
                end
                push!(rows,(;i,speed,c,tape=join(Int.(x),':'),v,grid=maximum(scores[grid]),half=maximum(scores),
                    a.lo,a.hi,a.gap,a.err,a.sec,a.status,more,q=join(a.q,':'),w=join(a.w,':')))
            end
        end
    end
    write3("E050.csv",rows)
end
run50()
