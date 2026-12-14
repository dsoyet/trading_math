include("E052.jl")
function run55(g)
    @assert 1<=g<=8
    path=joinpath(phase3,"E055-$g.csv")
    for i=g:8:64
        seed=3310000+i
        x=randn(Xoshiro(seed),6146)
        for t=2:length(x)
            x[t]=.9x[t-1]+sqrt(1-.9^2)*x[t]
        end
        c=sqrt(.1)
        for n in (96,384,1536,6144)
            r=x[1:n+2]
            y=(r[1:n]+r[3:end])/2
            W=pathdp(y,c)
            for (kind,s) in (("fixed",0),("unit",1),("observe",1),("execute",1))
                now()<limit3 || return
                seen3(path,"$i,$n,$kind,$s") && continue
                G=clocks(r,1;execution=kind=="execute",speed=kind=="observe" ? 2 : 1,changes=s)
                z=graphlp(G,c)
                w=compact52(G,z.w)
                q=join(("$t:"*string(z.q[t]) for t=1:n if z.q[t]!=W.q[t]),'|')
                naive=graphfloor(G,W.q)-c*turn(W.q)
                checkpoint3(path,(;i,n,kind,s,seed,sha=hash3(r),U=W.v,naive,z.lo,z.hi,z.gap,z.err,z.status,z.sec,q,w))
            end
        end
    end
end
run55(parse(Int,only(ARGS)))
