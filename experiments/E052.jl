include("phase3.jl")
include("../src/solve.jl")
include("../src/cost.jl")
include("../src/errorgraph.jl")
BLAS.set_num_threads(1)
function compact52(G,w)
    label=zeros(Int,length(G.first))
    used=zeros(Int,length(G.first))
    res=String[]
    for i in outarcs(G,1)
        label[G.arcs[i].b]=i
        push!(res,string(w[i]))
    end
    for u=2:length(label)-1
        a=label[u]
        for i in outarcs(G,u)
            e=G.arcs[i]
            e.t==0 && continue
            # Explicit edge metadata: next clock offset in 1:3
            j=e.offset+1
            v=e.b
            @assert label[v] in (0,j)
            label[v]=j
            if a!=j && w[i]>0
                push!(res,join((e.t,used[u],a,j,w[i]),':'))
            end
            used[v]=used[u]+(a!=j)
        end
    end
    join(res,'|')
end
function run52(g)
    @assert 1<=g<=8
    path=joinpath(phase3,"E052-$g.csv")
    for i=g:8:64
        seed=3010000+i
        x=randn(Xoshiro(seed),6146)
        for n in (96,384,1536,6144), (kind,s) in (("fixed",0),("middle",1),("observe",1),("execute",1),("observe",4),("execute",4))
            s==4 && n>384 && continue
            now()<limit3 || return
            seen3(path,"$i,$n,$kind,$s") && continue
            r=x[1:n+2]
            y=[(r[t]+r[t+1]+r[t+2])/3 for t=1:n]
            U=sum(abs,y)
            execution=kind=="execute"
            b=kind=="middle" ? n÷2 : 1
            G=clocks(r,1;execution,b,speed=execution ? 1 : 2,changes=s)
            z=graphlp(G,0.)
            w=compact52(G,z.w)
            q=join(("$t:"*string(z.q[t]) for t=1:n if z.q[t]!=sign(y[t])),'|')
            naive=graphfloor(G,sign.(y))
            checkpoint3(path,(;i,n,kind,s,seed,sha=hash3(r),U,naive,z.lo,z.hi,z.gap,z.err,z.status,z.sec,q,w))
        end
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && run52(parse(Int,only(ARGS)))
