include("phase3.jl")
include("read3.jl")
function risk62(q,x,j)
    prev=e=peak=dd=dpeak=under=net=0
    e1=e2=0
    pct=lev=roll=recover=loss=true
    for t=1:8
        y=q[t]
        if sign(y)!=sign(prev)
            loss &= net-abs(prev)>=-16
            net=-abs(y)
        else
            net-=abs(y-prev)
        end
        a=e-abs(y-prev)
        gain=4y*x[t+j]
        net+=gain
        b=a+gain
        e=b-(t==8 ? abs(y) : 0)
        prev=y
        lev &= 100abs(y)<=200+min(a,b)
        for v in (a,b,e)
            peak=max(peak,v)
            dd=max(dd,peak-v)
            pct &= 25*(peak-v)<=2*(200+peak)
        end
        roll &= t<2 || e>=e2
        e2,e1=e1,e
        dpeak=max(dpeak,e)
        under=e==dpeak ? 0 : under+1
        recover &= under<=2
    end
    loss &= net-abs(prev)>=-16
    e,dd,pct+2lev+4roll+8recover+16loss
end
function stats62(q,x)
    old=age=u=n=a=g=lastlot=0
    long=short=full=fixed=right=stop=fifo=true
    for t=1:9
        y=t==9 ? 0 : q[t]
        u+=abs(y-old)
        if sign(y)!=sign(old)
            long &= age!=1
            short &= age<=3
            age=g=lastlot=0
            if y!=0
                n+=1
                right &= y*x[t]>0
            end
        elseif y!=0
            stop &= g> -12
            fixed &= old==y
            if abs(y)>abs(old)
                fifo &= lastlot>=0
                lastlot=0
            end
        end
        if y!=0
            a+=1
            age+=1
            full &= abs(y)==2
            g+=4y*x[t+1]
            lastlot+=sign(y)*x[t+1]
        end
        old=y
    end
    v,d,s=10000,0,31
    for j=0:2
        e,h,f=risk62(q,x,j)
        v,d,s=min(v,e),max(d,h),s&f
    end
    mask=(u<=8)+2*(d<=16)+4*(s&3)+16long+32short+64*(n<=2)+128full+256*(a<=4)+128*(s&28)
    v,d,u,a,n,mask,fifo+2right+4fixed+8stop
end
function case62(i,side)
    rng=Xoshiro(4010000+i)
    x=rand(rng,1:4,10)
    z=rand(rng,(-1,1))
    for t=1:10
        t>1 && rand(rng,1:4)==1 && (z=-z)
        x[t]*=z*(iseven(t) ? side : 1)
    end
    best=fill(-10000,9,4096)
    wit=fill(-1,9,4096)
    lo=fill(10000,5,4096)
    hi=-lo
    cnt=zeros(Int,4096)
    pairs=Dict{Tuple{Int,Int},Tuple{Int,Int}}()
    for id=0:5^8-1
        q=ntuple(t->id÷5^(t-1)%5-2,8)
        v,d,u,a,n,mask,p=stats62(q,x)
        k=mask+1
        if v>get(pairs,(u,d),(-10000,0))[1]
            pairs[(u,d)]=(v,id)
        end
        if v>=best[1,k]
            vals=(u,a,n,sum(q),d)
            for r=1:5
                lo[r,k]=v>best[1,k] ? vals[r] : min(vals[r],lo[r,k])
                hi[r,k]=v>best[1,k] ? vals[r] : max(vals[r],hi[r,k])
            end
            cnt[k]=v>best[1,k] ? 1 : cnt[k]+1
        end
        for t=0:4
            r=t==0 ? 1 : 2t+((p>>(t-1))&1)
            if v>best[r,k]
                best[r,k],wit[r,k]=v,id
            end
        end
    end
    for b=0:11,k=1:4096
        l=((k-1)|(1<<b))+1
        l==k && continue
        if best[1,l]>=best[1,k]
            for r=1:5
                lo[r,k]=best[1,l]>best[1,k] ? lo[r,l] : min(lo[r,l],lo[r,k])
                hi[r,k]=best[1,l]>best[1,k] ? hi[r,l] : max(hi[r,l],hi[r,k])
            end
            cnt[k]=best[1,l]>best[1,k] ? cnt[l] : cnt[k]+cnt[l]
        end
        for r=1:9
            if best[r,l]>best[r,k]
                best[r,k],wit[r,k]=best[r,l],wit[r,l]
            end
        end
    end
    rows=NamedTuple[]
    for mask=0:4095
        count_ones(mask)<=2 || continue
        k=mask+1
        push!(rows,(;i,side,path=join(x,':'),mask,v=best[1,k],count=cnt[k],lo=join(lo[:,k],':'),hi=join(hi[:,k],':'),scores=join(best[:,k],':'),ids=join(wit[:,k],':')))
    end
    front=NamedTuple[]
    for ((u,d),(v,id)) in sort(collect(pairs))
        v>=0 || continue
        any(y->y[1][1]<=u && y[1][2]<=d && y[1]!=(u,d) && y[2][1]>=v,pairs) && continue
        push!(front,(;i,side,u,d,v,id))
    end
    rows,front
end
function run62()
    a,b=NamedTuple[],NamedTuple[]
    for i=1:32,s in (-1,1)
        now()<limit3 || return
        r,f=case62(i,s)
        append!(a,r)
        append!(b,f)
    end
    write3("E062.csv",a)
    write3("E062-front.csv",b)
end
run62()
