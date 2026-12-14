include("phase3.jl")
include("read3.jl")
p107(e,s)=32+2max(0,10-s)+e*max(0,9-s)
function hist107(n)
    N=256n+1
    (;cnt=zeros(Int,N),qlo=fill(n+1,N),qhi=zeros(Int,N),wlo=fill(n+1,N),whi=zeros(Int,N))
end
function add107(h,y,q,w,m)
    i=y+1
    h.cnt[i]+=m
    h.qlo[i]=min(h.qlo[i],q)
    h.qhi[i]=max(h.qhi[i],q)
    h.wlo[i]=min(h.wlo[i],w)
    h.whi[i]=max(h.whi[i],w)
end
function forward107(n,B,e,free,a)
    h=hist107(n)
    add107(h,0,0,0,1)
    X=zeros(Int128,2B+1,12)
    X[1,1]=1
    function extend(start,s,q,y,w,dead)
        p=p107(e,s)
        for l=2:min(6,n-start)
            for k=1:2B+1
                X[k,q+2]=0
            end
            loss=dead<<8
            for d=0:2B
                z=X[d+1,q+1]
                z==0 && continue
                if d==2B
                    loss+=z<<8
                    continue
                end
                X[max(1,d+2-2l)+1,q+2]+=z*(256-p)
                if d+2+2l>2B
                    loss+=z*p
                else
                    X[d+3+2l,q+2]+=z*p
                end
            end
            a*loss>(Int128(1)<<(8*(q+1))) && continue
            val=y+(256-2p)*l-256
            last=start+l
            add107(h,val,q+1,w,n-last+1)
            for wait=1:min(n-last-2,free ? n : 1)
                extend(last+wait,l+wait,q+1,val,w+wait-1,loss)
            end
        end
    end
    extend(0,10,0,0,0,0)
    h
end
function brute107(n,B,e,free,a)
    h=hist107(n)
    add107(h,0,0,0,1)
    for mask=1:(1<<(n+1))-1
        isodd(count_ones(mask)) && continue
        ts=[i for i=0:n if isodd(mask>>i)]
        op=ts[1:2:end]
        cl=ts[2:2:end]
        ls=cl.-op
        all(l->2<=l<=6,ls) || continue
        waits=op[2:end].-cl[1:end-1]
        !free && any(!=(1),waits) && continue
        ps=p107.(e,[10;diff(op)])
        q=length(ls)
        dead=val=Int128(0)
        for z=0:(1<<q)-1
            prob=Int128(1)
            x=peak=dd=0
            for i=1:q
                bad=isodd(z>>(i-1))
                prob*=bad ? ps[i] : 256-ps[i]
                x-=1
                dd=max(dd,peak-x)
                for _=1:ls[i]
                    x+=bad ? -2 : 2
                    peak=max(peak,x)
                    dd=max(dd,peak-x)
                end
                x-=1
                dd=max(dd,peak-x)
            end
            dd>2B && (dead+=prob)
            val+=prob*x
        end
        if a*dead<=Int128(256)^q
            y,r=divrem(128val,Int128(256)^q)
            @assert r==0
            add107(h,y,q,sum(waits)-length(waits),1)
        end
    end
    h
end
function case107(n,B,e,free,a)
    h=forward107(n,B,e,free,a)
    if n<=12
        @assert h==brute107(n,B,e,free,a)
    end
    best=findlast(>(0),h.cnt)-1
    rows=NamedTuple[]
    for pct in (100,95)
        r=cld(pct*best,100)+1:best+1
        push!(rows,(;n,B,e,free,pct,a,best,unit=256,total=sum(h.cnt),count=sum(h.cnt[r]),
            qlo=minimum(h.qlo[r]),qhi=maximum(h.qhi[r]),wlo=minimum(h.wlo[r]),whi=maximum(h.whi[r]),status="EXACT"))
    end
    println((n,e,free,a,best/256,rows[1].wlo,rows[2].wlo))
    rows
end
function run107()
    rows=NamedTuple[]
    for n in (12,18,24,30)
        B=floor(Int,log(n)/log(21/16))
        @assert (big(21)//16)^B<=n<(big(21)//16)^(B+1)
        for e=0:1,a in (100,40),free in (false,true)
            append!(rows,case107(n,B,e,free,a))
        end
    end
    write3("E107.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && now()<limit3 && run107()
