# Requires solve.jl and cost.jl. A layered DAG, one unit of flow from source to sink.
struct ErrorArc
    a::Int
    b::Int
    t::Int
    g::Float64
    offset::Int
end
struct ErrorGraph
    n::Int
    arcs::Vector{ErrorArc}
    first::Vector{Int}
end

function clocks(x,k;execution=true,b=1,speed=2k,changes=nothing,maxjump=2k+1)
    n=length(x)-2k
    @assert k>=0 && n>=1 && speed>=0 && b>=1 && all(isfinite,x)
    @assert changes===nothing || changes>=0
    p=cumsum([0.;x])
    arcs=ErrorArc[]
    starts=[1]
    layer=Dict((j,0)=>j+2 for j=0:2k)
    for j=0:2k
        push!(arcs,ErrorArc(1,j+2,0,0,j))
    end
    lastnode=2k+2
    for t=1:n
        future=Dict{Tuple{Int,Int},Int}()
        for ((i,d),a) in sort(collect(layer);by=last)
            push!(starts,length(arcs)+1)
            for j=max(0,i-speed):min(2k,i+speed)
                if execution
                    0<=1+j-i<=maxjump || continue
                elseif (t==1 || (t-1)%b!=0) && i!=j
                    continue
                end
                used=0
                if changes!==nothing
                    used=d+(i!=j)
                    used<=changes || continue
                end
                v=get!(future,(j,used)) do
                    lastnode+=1
                end
                g=execution ? p[t+j+1]-p[t+i] : x[t+j]
                push!(arcs,ErrorArc(a,v,t,g,j))
            end
        end
        layer=future
    end
    for a in sort(collect(values(layer)))
        push!(starts,length(arcs)+1)
        push!(arcs,ErrorArc(a,lastnode+1,0,0,0))
    end
    push!(starts,length(arcs)+1)
    ErrorGraph(n,arcs,starts)
end
outarcs(G,a)=G.first[a]:G.first[a+1]-1
function graphfloor(G,q)
    @assert length(q)==G.n
    z=zeros(length(G.first))
    for a=length(z)-1:-1:1
        z[a]=minimum(outarcs(G,a)) do i
            e=G.arcs[i]
            z[e.b]+(e.t==0 ? 0. : q[e.t]*e.g)
        end
    end
    z[1]
end
function graphmix(G,w)
    @assert length(w)==length(G.arcs) && all(isfinite,w)
    prob=zeros(length(G.first))
    prob[1]=1.
    g=zeros(G.n)
    err=0.
    for a=1:length(prob)-1
        ix=outarcs(G,a)
        total=sum(i->max(w[i],0.),ix)
        err=max(err,abs(total-prob[a]),-minimum(view(w,ix)))
        for i in ix
            e=G.arcs[i]
            mass=prob[a]*(total>0 ? max(0.,w[i])/total : 1/length(ix))
            prob[e.b]+=mass
            e.t>0 && (g[e.t]+=e.g*mass)
        end
    end
    (;g,err=max(err,abs(prob[end]-1)))
end
function graphlp(G,c)
    @assert c>=0
    model=labmodel()
    @variable(model,-1<=q[1:G.n]<=1)
    @variable(model,z[1:length(G.first)])
    fix(z[end],0.)
    rows=map(G.arcs) do e
        g=e.t==0 ? 0. : q[e.t]*e.g
        @constraint(model,z[e.a]-z[e.b]<=g)
    end
    fee=c>0 ? c*sum(tvvars(model,q)) : 0.
    @objective(model,Max,z[1]-fee)
    optimize!(model)
    assert_is_solved_and_feasible(model;dual=true)
    y=clamp.(value.(q),-1.,1.)
    w=-dual.(rows)
    mix=graphmix(G,w)
    lo=graphfloor(G,y)-c*turn(y)
    hi=pathdp(mix.g,c).v
    gap=max(abs(hi-lo),abs(objective_value(model)-lo))
    err=max(mix.err,maximum(abs,y-value.(q)))
    @assert err<1e-6 && gap<=1e-6*max(1.,abs(hi)) (err,gap)
    (;q=y,w,lo,hi,gap,err,status=termination_status(model),sec=solve_time(model))
end

function bands(x,k,c)
    @assert length(x)>2k>=0 && c>=0
    p=cumsum([0.;x])
    lo=[minimum(@view p[t:t+2k])-c for t=1:length(p)-2k]
    hi=[maximum(@view p[t:t+2k])+c for t=1:length(p)-2k]
    (;lo,hi)
end
function bandprice(B)
    (;lo,hi)=B
    s=copy(lo)
    for i=length(lo)-1:-1:1
        s[i]=clamp(s[i+1],lo[i],hi[i])
    end
    for i=2:length(s)
        s[i]=clamp(s[i-1],lo[i],hi[i])
    end
    (;v=sum(abs,diff(s)),s)
end
function bandfloor(B,q)
    d=diff([0.;q;0.])
    sum(d[t]>0 ? -B.hi[t]*d[t] : -B.lo[t]*d[t] for t in eachindex(d))
end
function bandpath(B)
    # Comparisons for each transition use the entire gross/net cash balance.
    n=length(B.lo)-1
    prev=[-Inf,0.,-Inf]
    back=zeros(Int,3,n+1)
    for t=1:n+1
        new=zeros(3)
        for j=1:3
            new[j],back[j,t]=findmax(ntuple(i->prev[i]-(j-i)*(j>=i ? B.hi[t] : B.lo[t]),3))
        end
        prev=new
    end
    q=zeros(n)
    j=2
    for t=n:-1:1
        j=back[j,t+1]
        q[t]=j-2
    end
    (;q,v=prev[2])
end
