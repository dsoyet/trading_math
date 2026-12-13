include("tables.jl")
function verify39(a,e)
    n=Int(a.n)
    x=randn(Xoshiro(Int(a.seed)),n+2)
    @assert bytes2hex(sha256(reinterpret(UInt8,x)))==a.hash
    w=[a.left,a.center,a.right]
    @assert abs(sum(w)-1)<1e-8 && minimum(w)>=0
    q=read!(joinpath(phase,"E0$e-$(Int(a.i))-$(a.H).bin"),zeros(n))
    paths=[cumsum([0.;q.*x[j:j+n-1]]) for j=1:3]
    js=e==39 ? [2] : 1:3
    @assert maximum(maximum(accumulate(max,paths[j]).-paths[j]) for j in js)<=a.H+1e-7
    @assert abs(minimum(last,paths)-a.lo)<1e-7 && maximum(abs,q)<=1
    g=[sum(x[t+j-1]*w[j] for j=1:3) for t=1:n]
    r=x[2:end-1]
    idx=a.indices=="" ? Int[] : a.indices isa Number ? [Int(a.indices)] : parse.(Int,split(a.indices,":"))
    @assert length(idx)==a.disjoint && all(diff(idx).>=(e==39 ? 3 : 4))
    bound=a.hi
    for t in idx
        d=sign(r[t+1])
        A=-d*r[t-1]
        b=-d*r[t]
        H=a.H
        @assert A>=H && b>0 && d*r[t+1]>=H
        if e==39
            @assert b>H
            improvement=min(-d*g[t-1],d*g[t]*H/b,d*g[t+1]*(1-H/b))
        else
            @assert -d*x[t-1]>=H && b<H && min(d*r[t+2],d*x[t+4])>=0
            u=(H-b)/A
            @assert d*(u*r[t+1]+r[t+2]+x[t+4])>=H
            improvement=min(-d*g[t-1],d*g[t]*u,d*(g[t+1]-b/A*g[t])*(1-H/(A+b)),d*g[t+2])
        end
        @assert improvement>0
        bound-=improvement
    end
    @assert abs(bound-a.noAddUpper)<1e-7
end
function main()
    out=NamedTuple[]
    for e in (39,40)
        rows=[r for i=1:4 for r in table("E0$e-$i.csv")]
        @assert length(rows)==(e==39 ? 96 : 64)
        foreach(r->verify39(r,e),rows)
        for (H,g) in grouped(a->a.H,rows)
            push!(out,(;e,H,n=length(g),strict=count(a->a.noAddUpper<a.lo-1e-6,g),
                forced999=count(a->a.noAddUpper<.999a.lo-1e-6,g),forced99=count(a->a.noAddUpper<.99a.lo-1e-6,g),
                avgLower=mean(a.costLower for a in g),maxLower=maximum(a.costLower for a in g),
                maxGap=maximum(abs(a.gap) for a in g)))
        end
    end
    writetable("summary039.csv",out)
end
main()
