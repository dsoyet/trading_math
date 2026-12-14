include("phase3.jl")
include("read3.jl")
function formula84(n,kind,r,L,C,risk)
    m,M,d=kind==:joint ? (1,6,2) : (3,4,8)
    g=2+r
    V=qbest=Sbest=0
    for q=1:fld(n+g,m+g)
        S=min(q*M,n-(q-1)*g)
        prefix(j)=min(j*M,S-(q-j)*m)
        slack(j)=(C-1-j*d)*L-33+3*((L-1)*prefix(j)-j*g)
        min(slack(0),slack(q-1))>=0 || continue
        if risk>=3
            k=risk==3 ? 20 : 10
            C>=k && (q==1 || C+3prefix(1)-d+1>=2k) || continue
        else
            q==1 || risk==2 || continue
        end
        val=3S-q*d
        if val>V
            V,qbest,Sbest=val,q,S
        end
    end
    V,qbest,Sbest
end

function brute84(kind,r,L,C,risk)
    shifts=kind==:joint ? [(i,i) for i=-1:1] : [(i,j) for i=-1:1 for j=-1:1]
    ts=NTuple{3,Int}[]
    best=plans=history=0
    function visit(t)
        plans+=1
        ok=true
        gain=typemax(Int)
        for errors in Iterators.product(fill(shifts,length(ts))...)
            history+=1
            e=p=C
            for ((a,b,s),(i,j)) in zip(ts,errors)
                for u=a+i:b+j+1
                    e+=u==a+i || u>b+j ? -1 : 3s
                    p=max(p,e)
                    if u<=b+j
                        ok &= 30+3u<=L*e
                    end
                    ok &= risk<=2 ? p-e<=risk : (risk==3 ? 20 : 10)*(p-e)<=p
                end
            end
            gain=min(gain,e-C)
        end
        ok && (best=max(best,gain))
        for a=t:8,b=a+1:9,s in (-1,1)
            all(1<=b+j-a-i<=6 for (i,j) in shifts) || continue
            push!(ts,(a,b,s))
            visit(b+2+r)
            pop!(ts)
        end
    end
    visit(0)
    best,plans,history
end
function run84()
    rows=NamedTuple[]
    for kind in (:joint,:independent),r in (0,2)
        critical=kind==:joint ? 3(8+r)//16 : 3(6+r)//4
        for C in (20,400),L in (C==20 ? unique([3//2,7//4,2,3,5,9,critical]) : [3//1]),risk=1:4,n in (9,90,900,9000)
            v,q,S=formula84(n,kind,r,L,C,risk)
            plans=histories=0
            if n==9
                w,plans,histories=brute84(kind,r,L,C,risk)
                @assert v==w (kind,r,L,C,risk,v,w)
            end
            push!(rows,(;kind,r,C,L,critical,risk,n,lower=v,upper=v,q,S,plans,histories,status=n==9 ? "ENUM" : "FORMULA"))
        end
    end
    write3("E084.csv",rows)
end
if abspath(PROGRAM_FILE)==(@__FILE__) && now()<limit3
    run84()
end
