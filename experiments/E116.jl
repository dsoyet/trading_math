include("phase3.jl")
include("read3.jl")
function brute116(m,mask,step,cap,total,budget)
    best=-1
    ways=0
    for z in Iterators.product(fill(0:step:cap,m)...)
        sum(z)>total && continue
        p=200
        e=0
        ok=true
        for i=1:m
            peak=e
            e-=z[i]
            dd=peak-e
            start=p
            p+=3
            e+=z[i]*(p-start)
            peak=max(peak,e)
            e-=z[i]
            dd=max(dd,peak-e)
            isodd(mask>>(i-1)) && dd>budget && (ok=false;break)
        end
        ok || continue
        if e>best
            best=e
            ways=1
        elseif e==best
            ways+=1
        end
    end
    best,ways
end
function row116(m,q,w,step,mask)
    cap=q==0 ? 2 : 2*(1+w)
    total=q==0 ? 2 : 2*(m+q*w)
    budget=q==0 ? 1 : 2
    a=zeros(Int,total+1)
    a[1]=1
    for j=1:m
        h=isodd(mask>>(j-1)) ? budget : cap
        b=zeros(Int,total+1)
        for i=0:total,x=0:step:min(h,total-i)
            b[i+x+1]+=a[i+1]
        end
        a=b
    end
    v=findlast(>(0),a)-1
    count=a[v+1]
    if m<=4
        @assert brute116(m,mask,step,cap,total,budget)==(v,count)
    end
    k=count_ones(mask)
    if q==0
        @assert v==(step==2 && k==m ? 0 : 2)
    else
        @assert v==2*(m+w*min(q,m-k))
    end
    (;m,q,w,step,mask,k,lower=v,upper=v,unit=2,count,status="EXACT")
end
function run116()
    rows=[row116(m,q,w,step,mask) for m=2:8 for q=0:m for w=1:(q==0 ? 1 : 2)
        for step=1:2 for mask=0:(1<<m)-1]
    @assert all(x->x.count>0,rows)
    println((length(rows),maximum(x.count for x in rows)))
    write3("E116.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && now()<limit3 && run116()
