include("E083.jl")
function independent83(r)
    @assert r.L==2
    x=d053(r.i,r.side)
    p=cumsum([200-x[1];x])
    gap=2+2r.g
    options=[Tuple{Int,Int,Int,Int,Vector{Tuple{Int,Int}}}[] for _=0:64]
    bound=zeros(Int,68)
    for a=61:-1:0
        bound[a+1]=bound[a+2]
        for b=a+3:64,s in (-1,1)
            times=[(a+i,b+j) for i=-1:1 for j=-1:1 if i==j || r.kind=="independent"]
            r.H&1!=0 && any(t->t[2]-t[1]<4,times) && continue
            r.H&2!=0 && any(t->t[2]-t[1]>9,times) && continue
            v=minimum(2s*sum(@view x[u+2:w+1])-2 for (u,w) in times)
            push!(options[a+1],(a,b,s,v,times))
            bound[a+1]=max(bound[a+1],v+bound[min(68,b+gap+1)])
        end
    end
    threshold=cld(19r.lower,20)
    outcomes=NTuple{4,Int}[]
    function visit(t,accounts,M,n,A)
        z=minimum(keys(accounts))-50
        z>=threshold && push!(outcomes,(z,M,n,A))
        for i=t+1:62
            z+bound[i]<threshold && break
            for (a,b,s,v,times) in options[i]
                z+v+bound[min(68,b+gap+1)]>=threshold || continue
                next=Dict{Int,Int}()
                valid=true
                dd=M
                for (e,m) in accounts,(u,w) in times
                    cash=e-1
                    peak=m
                    for j=u:w
                        j>u && (cash+=2s*x[j+1])
                        peak=max(peak,cash)
                        dd=max(dd,peak-cash)
                        valid &= cash*200>=47p[j+2] && (r.D!=2 || 10cash>=9peak)
                    end
                    cash-=1
                    dd=max(dd,peak-cash)
                    valid &= (r.D!=1 || dd<=5) && (r.D!=2 || 10cash>=9peak)
                    valid || break
                    next[cash]=max(peak,get(next,cash,50))
                end
                valid && visit(b+gap,next,dd,n+1,A+b-a)
            end
        end
    end
    visit(0,Dict(50=>50),0,0,0)
    @assert maximum(first,outcomes)==r.lower && length(outcomes)==r.count
    @assert extrema(t->t[2],outcomes)==(r.minDD,r.maxDD)
    @assert extrema(t->t[3],outcomes)==(r.minN,r.maxN)
    @assert extrema(t->t[4],outcomes)==(r.minA,r.maxA)
end

function check83()
    raw=rows3("E083.csv")
    by=Dict((r.i,r.side,r.kind,r.g,r.H,r.L,r.D)=>r for r in raw)
    pairs=[(by[r.i,r.side,r.kind,r.g,r.H-2,r.L,r.D],r) for r in raw if r.H>=2 && r.L==2 && r.lower>0]
    strict=filter(z->z[1].maxDD<z[2].minDD,pairs)
    @assert length(strict)==20
    for (a,b) in strict
        independent83(a)
        independent83(b)
    end
    println("strict pairs ",length(strict)," on ",length(unique((r.i,r.side) for (r,_) in strict))," paths")
end
abspath(PROGRAM_FILE)==(@__FILE__) && check83()
