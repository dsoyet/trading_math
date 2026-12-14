include("phase3.jl")
include("read3.jl")
include("../src/ticketclock.jl")
function d071(K,kind,u)
    m=2K+(kind==:joint ? 2 : 1)
    n=2m+2K
    function price(t)
        t>=2m+K && return kind==:joint ? 8 : 7
        if kind==:joint
            t<=K && return t<=u ? 0 : 2
            t==K+1 && return 6
            return t<=m+u ? 4 : 5
        end
        t<=K && return 0
        t<=m+u && return 3
        t==m+u+1 && return 6
        4
    end
    200 .+ price.(-K:n+K),m,n
end
function case110(K,kind,u,v,D)
    P,m,n=d071(K,kind,u)
    T=timing(K,kind)
    function play(a,side,i,j,e,peak)
        l=a+i+K+1
        r=a+m+j+K+1
        e-=1
        for k=l:r+1
            if k==r+1
                e-=1
            elseif k>l
                e+=2side*(P[k]-P[k-1])
            end
            peak=max(peak,e)
            (D==1 ? peak-e>5 : 9peak>10e) && return -1,-1
        end
        e,peak
    end
    solo=40
    for a=0:n-m,side in (-1,1)
        solo=max(solo,minimum(first(play(a,side,i,j,40,40)) for (i,j) in T))
    end
    best=fill(solo,4)
    for side in (-1,1)
        paths=NamedTuple[]
        for (i,j) in T
            e,peak=play(0,side,i,j,40,40)
            e<0 && break
            x=minimum(first(play(m+2K,1,h,k,e,peak)) for (h,k) in T)
            y=minimum(first(play(m+2K,-1,h,k,e,peak)) for (h,k) in T)
            merged=(kind==:joint || i==0) && j in (u,v)
            code=(0,(i,j),merged ? (0,u) : (i,j),(j+K)÷2)
            push!(paths,(;code,e,x,y))
        end
        length(paths)==length(T) || continue
        for t=1:4
            val=typemax(Int)
            for label in unique(r.code[t] for r in paths)
                group=filter(r->r.code[t]==label,paths)
                val=min(val,max(minimum(z.e for z in group),minimum(z.x for z in group),minimum(z.y for z in group)))
            end
            best[t]=max(best[t],val)
        end
    end
    none,full,collision,paired=best.-40
    @assert none==collision==4 && full==6
    @assert kind==:joint || paired==full
    (;K,kind,u,v,D,m,n,none,full,collision,paired,unit=2,status="EXACT")
end
function run110()
    rows=[case110(K,kind,u,v,D) for K=1:4 for kind in (:joint,:independent)
        for u=-K:K for v=u+(kind==:joint ? 1 : 2):K for D=1:2]
    println((length(rows),count(z->z.paired<z.full,rows)))
    write3("E110.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && now()<limit3 && run110()
