using Random
const budgets = (1,2,4,8,16,64)
# At cap two an increase is 1 -> 2. FIFO leaves the newest unit after a reduction.
function violates(q,r)
    old=price=basis=0
    for i in 1:5
        x=q[i]
        if old*x<=0
            basis=price
        elseif abs(x)>abs(old)
            old*(price-basis)<0 && return true
            basis=price
        end
        price+=r[i+1]
        old=x
    end
    false
end
function profile(q,r,c,K)
    a=b=h=0
    g=typemax(Int)
    for k in -K:K
        y=m=prev=0
        for i in 1:6
            x=i==6 ? 0 : q[i]
            for dy in (-c*abs(x-prev), i==6 ? 0 : x*r[i+1+k])
                y+=dy
                m=max(m,y)
                a=max(a,-y)
                b=max(b,4m-5y)
                h=max(h,m-y)
            end
            prev=x
        end
        g=min(g,y)
    end
    (;a,b,h,g)
end
function frontier(r,c=0,step=1,K=1)
    @assert length(r)==7 && step in (1,2) && K in (0,1)
    # peak, off peak E=5S+4, amount, unrestricted
    v=zeros(Int,2,19)
    witness=fill(ntuple(_->0,5),2,19)
    for q in Iterators.product(ntuple(_->-2:step:2,5)...)
        p=profile(q,r,c,K)
        p.g<=0 && continue
        lastrow=violates(q,r) ? 1 : 2
        for j in 1:19
            s=budgets[mod1(j,6)]
            ok=j<=6 ? p.b<=5s : j<=12 ? p.a<=s && p.b<=5s+4 : j<=18 ? p.h<=s : true
            ok || continue
            for t in 1:lastrow
                if p.g>v[t,j]
                    v[t,j]=p.g
                    witness[t,j]=q
                end
            end
        end
    end
    v,witness
end
function study(paths)
    io=IOBuffer()
    println(io,"fee,step,K,model,S,n,sumV,sumBan,active,exact,p99,p95")
    for (c,d,k) in ((0,1,1),(1,1,1),(0,2,1),(0,1,0))
        vs=[first(frontier(r,c,d,k)) for r in paths]
        for j in 1:18
            a=[v[1,j] for v in vs]
            b=[v[2,j] for v in vs]
            model=("peak","below","amount")[cld(j,6)]
            n(t)=count(100b .< t*a)
            println(io,join((c,d,k,model,budgets[mod1(j,6)],length(a),sum(a),sum(b),
                count(v->v[1,j]<v[1,19],vs),n(100),n(99),n(95)),","))
        end
    end
    String(take!(io))
end
function artificial()
    rng=Xoshiro(4164)
    [rand(rng,-5:5,7) for _ in 1:256]
end
if abspath(PROGRAM_FILE)==@__FILE__
    write(joinpath(@__DIR__,"../results/E154.csv"),study(artificial()))
end
