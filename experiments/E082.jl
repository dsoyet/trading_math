include("phase3.jl")
include("read3.jl")
function case82(K,m,r)
    n=9
    plan=Tuple{Int,Int}[]
    best=fill(-1,13,2)
    witness=fill(("",0,0),13,2)
    plans=histories=0
    function visit(a)
        plans+=1
        valid=true
        worst=worstnet=draw=0
        value=typemax(Int)
        for shifts in Iterators.product(fill(-K:K,length(plan))...)
            histories+=1
            cash=peak=liquid=50
            days=other=0
            side=0
            exitday=typemax(Int)
            j=1
            for day=-K:n+K
                if side!=0
                    cash+=3side
                    peak=max(peak,cash)
                    valid &= cash>=49
                    if day==exitday
                        cash-=1
                        side=0
                    end
                end
                if j<=length(plan) && day==plan[j][1]+shifts[j]
                    @assert side==0
                    side=plan[j][2]
                    cash-=1
                    valid &= cash>=49
                    exitday=day+m
                    j+=1
                end
                draw=max(draw,peak-cash)
                days=cash<peak ? days+1 : 0
                worst=max(worst,days)
                net=cash-abs(side)
                liquid=max(liquid,net)
                other=net<liquid ? other+1 : 0
                worstnet=max(worstnet,other)
            end
            @assert side==0 && j==length(plan)+1
            value=min(value,cash-50)
        end
        if valid && draw<=2
            word=isempty(plan) ? "empty" : join(("$(a):$(s)" for (a,s) in plan),'|')
            for (j,w) in enumerate((worst,worstnet)),h=w:12
                if value>best[h+1,j]
                    best[h+1,j]=value
                    witness[h+1,j]=(word,w,draw)
                end
            end
        end
        for t=a:n-m,s in (-1,1)
            push!(plan,(t,s))
            visit(t+m+2K+r)
            pop!(plan)
        end
    end
    visit(0)
    rows=NamedTuple[]
    for h=0:12,j=1:2
        V=best[h+1,j]
        cap(a)=max(0,1+fld(n-m-a,m+2K+r))
        count=m==1 ? cap(max(0,n+2K+1-h)) : h<=2K ? 0 : h<r+4K+1 ? 1 : cap(0)
        j!=1 || @assert V==(3m-2)*count
        r==0 || j!=2 || @assert V==(h==0 ? 0 : (3m-2)*cap(0))
        word,w,draw=witness[h+1,j]
        push!(rows,(;K,m,r,h,j,plans,histories,lower=V,upper=V,status="EXACT",word,w,draw))
    end
    rows
end
function run82()
    rows=NamedTuple[]
    for K=0:2,m=1:3,r=0:2
        now()<limit3 || return
        append!(rows,case82(K,m,r))
    end
    @assert length(rows)==702
    write3("E082.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && run82()
