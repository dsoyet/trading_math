include("phase3.jl")
include("read3.jl")
const R135=Rational{Int}
function smooth135(y,w)
    n=length(y)
    for u in Iterators.product(fill(-1:1,n-1)...)
        v=[0;Int[u...];0]
        r=fill(0//1,n)
        a=1
        for b=1:n
            b<n && v[b+1]==0 && continue
            r[a:b].=(sum(y[a:b])+(v[b+1]-v[a])/w)/(b-a+1)
            a=b+1
        end
        all(sign.(diff(r)).==v[2:end-1]) || continue
        flux=cumsum(w.*(r.-y))
        last(flux)==0 && maximum(abs,flux)<=1 && return r
    end
    error("no KKT solution")
end
function check135(y,w)
    n=length(y)
    r=smooth135(y,w)
    scores=Dict{Int,R135}()
    for mask=0:2^n-1
        q=[2*((mask>>(i-1))&1)-1 for i=1:n]
        j=sum(q)
        b=w*sum(q.*y)-sum(abs,diff(q);init=0)
        scores[j]=max(get(scores,j,b),b)
    end
    cuts=R135[]
    for j in keys(scores),k in keys(scores)
        j==k && continue
        push!(cuts,(scores[k]-scores[j])/(w*(j-k)))
    end
    append!(cuts,-r)
    t=maximum(abs,cuts)+1
    append!(cuts,[-t,0,t])
    sort!(unique!(cuts))
    env(x)=maximum(w*j*x+b for (j,b) in scores)
    h=R135[]
    for x in cuts
        z=env(x)
        @assert z==w*sum(abs,x.+r)
        push!(h,z-n*w*abs(x))
    end
    val=sum((h[i+1]+h[i])*(cuts[i+1]-cuts[i])/2 for i=1:length(h)-1)
    @assert val==w*sum(abs2,r)
    cost=w*sum(abs2,y.-r)+2sum(abs,diff(r);init=0)
    @assert cost+val==w*sum(abs2,y)
    length(cuts),val,cost
end
function run135()
    rows=NamedTuple[]
    for n=1:6,w in (1//2,1//1,2//1)
        a=[check135(collect(y),w) for y in Iterators.product(fill((-2,0,2),n)...)]
        push!(rows,(;n,w,count=length(a),cuts=sum(first,a),energy=sum(x->x[2],a),cost=sum(last,a),status="EXACT"))
    end
    write3("E135.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && run135()
