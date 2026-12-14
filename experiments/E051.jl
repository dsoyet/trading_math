include("phase3.jl")
include("read3.jl")
include("../src/solve.jl")
include("../src/cost.jl")
include("../src/errorgraph.jl")
# States are absolute time, first and last hit. No graph solver used here.
function hits51(k,R,a,w,n)
    layer=Set((j,-1,-1) for j=-k:k)
    for t=1:n
        layer=Set((j,a<=j<a+w ? (l<0 ? t : l) : l,a<=j<a+w ? t : h)
            for (i,l,h) in layer for j=max(i,t-k):min(i+R,t+k))
    end
    Set((l,h) for (_,l,h) in layer)
end
function check51(k,R,w)
    a=k+1
    n=a+w+k
    x=zeros(n+2k)
    x[a+k]=12
    x[a+w+k]=-12
    G=clocks(x,k;maxjump=R)
    hits=hits51(k,R,a,w,n)
    skip=(-1,-1) in hits
    L=w÷R
    nu=skip ? 0 : 1+cld(max(2k+1-w,0),L)
    @assert skip==(w<R)
    A=a+w-1-k
    nodes=Int[a-k]
    if !skip
        push!(nodes,A+1)
        append!(nodes,[A+1+j*L for j=1:nu-1])
        @assert all((i,j-1) in hits for (i,j) in zip(nodes,Iterators.drop(nodes,1)))
    end
    floor51(q)=12minimum(l<0 ? 0. : q[l]-q[h+1] for (l,h) in hits)
    # Every required drop of d integer ticks adds a forward difference constraint.
    # Feasibility in [-M,M] is equivalent to keeping the greedy maximum >= -M.
    function ticks(M)
        skip && return 0
        for d=2M:-1:0
            q=fill(M,n)
            for t=1:n,(l,h) in hits
                if h+1==t
                    q[t]=min(q[t],q[l]-d)
                end
            end
            minimum(q)>=-M && return d
        end
        error()
    end
    amounts=[ticks(M) for M=1:3]
    results=NamedTuple[]
    for c in (0,1,3)
        r=graphlp(G,c)
        exact=skip ? 0. : max(0,12-2nu*c)*2/nu
        @assert abs(exact-r.lo)<1e-7 && abs(floor51(r.q)-c*turn(r.q)-exact)<1e-7
        if exact>0
            @assert maximum(abs,r.q[nodes].-range(1.,-1.;length=nu+1))<1e-7
        end
        for M=1:3
            d=amounts[M]
            @assert d==(skip ? 0 : 2M÷nu)
            q=fill(min(nu*d,M),n)
            for j=0:nu-1
                q[A+j*L+1:end].-=d
            end
            @assert floor51(q)==12d && turn(q)==2d*nu && maximum(abs,q)<=M
        end
        push!(results,(;k,R,w,c,nu,hitsets=length(hits),exact,d1=amounts[1],d2=amounts[2],d3=amounts[3],
            r.lo,r.hi,r.err,r.gap,r.status,r.sec,q=join(r.q,':'),flow=join(r.w,':')))
    end
    results
end
function run51()
    rows=NamedTuple[]
    for k=0:4,R=1:2k+1,w=1:2k+3
        now()<limit3 || return
        append!(rows,check51(k,R,w))
    end
    write3("E051.csv",rows)
end
run51()
