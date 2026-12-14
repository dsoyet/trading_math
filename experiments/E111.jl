include("E109.jl")
function d072(N,w)
    p=Int[]
    for j=0:N-1
        base=(200+(w==5 ? 2j : 0))*2N
        append!(p,base .+ [0,0,0,2N+2,8N])
        w==6 && push!(p,base+4N)
    end
    w==5 && push!(p,(200+2N)*2N)
    p
end
function graph111(N,w,kind)
    p=d072(N,w)
    n=length(p)-3
    graph=[NamedTuple[] for i=0:n]
    for a=0:n-3,side in (-1,1)
        z=NamedTuple[]
        for (i,j) in timing(1,kind)
            k=a+2+i
            path=[0;p[k:a+5+j].*side .- (p[k]*side+N)]
            push!(path,path[end]-N)
            peak=accumulate(max,path)
            push!(z,(;gain=last(path),d=last(peak)-last(path),u=minimum(path),
                fixed=maximum(peak.-path),pct=maximum(9peak.-10path)))
        end
        push!(graph[a+1],(;z,after=min(n,a+5)))
    end
    graph
end
function solve111(G,N,D,mode,prune)
    memo=Dict{NTuple{3,Int},Int}()
    function opt(t,e,s)
        t>=length(G)-1 && return e
        key=(t,e,s)
        haskey(memo,key) && return memo[key]
        best=opt(t+1,e,s)
        for edge in G[t+1]
            prune && any(x->x.gain<=0,edge.z) && continue
            any(x->s+10x.u<0 || (D==1 ? x.fixed>5N : e<x.pct),edge.z) && continue
            next=Dict{Int,Tuple{Int,Int}}()
            for (j,x) in enumerate(edge.z)
                l=mode==:full ? j : mode==:bit ? Int(x.gain>=2N) : 0
                a=e+x.gain
                b=min(s+10x.gain,D==1 ? 50N-10x.d : a-9x.d)
                i,k=get(next,l,(a,b))
                next[l]=(min(i,a),min(k,b))
            end
            best=max(best,minimum(opt(edge.after,i,k) for (i,k) in values(next)))
        end
        memo[key]=best
        best
    end
    opt(0,43N,D==1 ? 50N : 43N)-43N,length(memo)
end
function run111()
    rows=NamedTuple[]
    for N in [2:12;16;24;32],w=5:6,kind in (:joint,:independent)
        G=graph111(N,w,kind)
        for D=1:2,mode in (:none,:bit,:full)
            v,nodes=solve111(G,N,D,mode,true)
            if N<=4
                @assert v==first(solve111(G,N,D,mode,false))
            end
            @assert v==(mode==:none ? 2 : 2N)
            push!(rows,(;N,w,kind,D,mode,n=length(G)-1,unit=2N,lower=v,upper=v,nodes,status="EXACT"))
        end
    end
    println((length(rows),maximum(z.nodes for z in rows)))
    write3("E111.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && now()<limit3 && run111()
