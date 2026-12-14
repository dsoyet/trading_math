include("E149.jl")
const money151=1<<34
const prob151=1<<56
function price151(n,B,h)
    fee=h<<16
    a=zeros(Int,2,B+2,6)
    q=similar(a)
    fill!(q,0)
    for t=1:n,i=1:2,D=0:B+1
        best=chance=0
        for z=1:4
            w,l=actions149[z]
            d=w+l
            d>t && continue
            p=p149(2,i,w)
            j=mod(t-d,6)+1
            g=D>B ? B+2 : 1+max(D-l,0)
            f=min(B+2,D+l+1)
            hit=D<=B<D+l
            v=fld((16-2p)*money151*l+(16-p)*a[1,g,j]+p*(a[2,f,j]-hit*fee),16)
            if v>best
                best=v
                chance=((16-p)*q[1,g,j]+p*(q[2,f,j]+hit*prob151))÷16
            end
        end
        a[i,D+1,mod(t,6)+1]=best
        q[i,D+1,mod(t,6)+1]=chance
    end
    v=a[1,1,mod(n,6)+1]
    p=q[1,1,mod(n,6)+1]
    lower=big(v)//money151+(big(fee)//money151)*(p//prob151)
    upper=(20*(big(v)+n)+fee)//(20money151)
    (;h,p,lower,upper)
end
function bound151(n,B)
    x=price151(n,B,0)
    hi=x.upper
    y=x
    if 20*(x.p+n)>prob151
        y=price151(n,B,32n<<18)
        @assert 20*(y.p+n)<=prob151
        hi=min(hi,y.upper)
        while y.h-x.h>1
            z=price151(n,B,(x.h+y.h)÷2)
            hi=min(hi,z.upper)
            if 20*(z.p+n)>prob151
                x=z
            else
                y=z
            end
        end
    end
    w=y.h==0 ? big(0)//1 : (big(prob151)-20*(y.p+n))//(20*(x.p-y.p))
    @assert 0<=w<=1
    lo=w*x.lower+(1-w)*y.lower
    @assert lo<=hi
    (;n,B,lo=floor(Int,lo*money151),hi=ceil(Int,hi*money151),h1=x.h,h2=y.h,p1=x.p,p2=y.p,status="BOUNDED")
end
function brute151(n,B)
    function tree(t,e,peak,i,bad)
        pairs=Set([(bad ? 16^t : 0,0)])
        for (w,l) in actions149
            h=t-w-l
            h<0 && continue
            p=p149(2,i,w)
            left=tree(h,e+l,max(peak,e+l),1,bad)
            right=tree(h,e-l,peak,2,bad || peak-e+l>B)
            c=16^(w+l-1)
            for (u,x) in left,(v,y) in right
                push!(pairs,(c*((16-p)*u+p*v),c*((16-p)*x+p*y+(16-2p)*l*16^h)))
            end
        end
        pairs
    end
    pts=Tuple{Int,Int}[]
    for (u,x) in sort!(collect(tree(n,0,0,1,false));by=z->(z[1],-z[2]))
        (isempty(pts) || x>last(pts)[2]) && push!(pts,(u,x))
    end
    d=16^n
    best=0//1
    for (u,x) in pts
        20u<=d || continue
        best=max(best,x//d)
        for (v,y) in pts
            20v>d && y>x || continue
            best=max(best,((20v-d)*x+(d-20u)*y)//(20*(v-u)*d))
        end
    end
    best
end
function run151(;audit=false)
    for n=1:5,B=1:3
        z=bound151(n,B)
        @assert z.lo//money151<=brute151(n,B)<=z.hi//money151
    end
    rows=NamedTuple[]
    for n in (256,4096,65536),B in (4,8,12,16)
        now()+Minute(2)<limit3 || error("deadline")
        !audit && seen3(joinpath(phase3,"E151.csv"),"$n,$B") && continue
        z=bound151(n,B)
        audit ? push!(rows,z) : checkpoint3(joinpath(phase3,"E151.csv"),z)
        println((n,B,z.lo/money151/n,(z.hi-z.lo)/money151))
        flush(stdout)
    end
    audit && write3("E151.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && run151()
