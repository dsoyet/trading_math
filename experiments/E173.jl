isdefined(@__MODULE__,:meta170) || include("E170.jl")
# Three orders. The set of queued fills equals the ordered subset of the bands.
function gain173(p,t,h,x,y,g,kind,k)
    price(v)=p[257+v]
    fee=abs(x)+abs(y-x)+abs(y)
    nominal(d)=-x*price(t+d)+(x-y)*price(t+g+d)+y*price(t+h+d)-fee
    kind==:joint && return minimum(nominal,-k:k)
    function independent(lo,hi)
        best=a=NA163
        j=t+lo
        tail=fill(NA163,hi-lo+1)
        z=NA163
        e=t+h+hi
        for d in hi:-1:lo
            while e>=max(t+h+lo,t+g+d)
                z=min(z,y*price(e))
                e-=1
            end
            tail[d-lo+1]=z
        end
        for d in lo:hi
            while j<=min(t+hi,t+g+d)
                a=min(a,-x*price(j))
                j+=1
            end
            best=min(best,a+(x-y)*price(t+g+d)+tail[d-lo+1]-fee)
        end
        best
    end
    kind==:ind ? independent(-k,k) : min(independent(-k,0),independent(0,k))
end
function study173(i)
    p=[0;cumsum(path163(i))]
    io=IOBuffer()
    for kind in (:joint,:mix,:ind)
        # base, stressed, tag, nominal gap, worst actual gap
        rows=[(0,0,0,10000,10000)]
        for t in (0,384,768),x in (-8,-6,-4,-2,2,4,6,8),y in sign(x).*(2:2:8),g in 16:16:496
            x==y && g!=16 && continue
            add=abs(y)>abs(x)
            v=x*(p[257+t+g]-p[257+t])
            mask=add ? (v<0 ? 1 : v>0 ? 2 : 4) : 0
            a=gain173(p,t,512,x,y,g,:joint,0)
            w=gain173(p,t,512,x,y,g,kind,64)
            dist=kind==:joint ? g : max(0,g-(kind==:ind ? 128 : 64))
            push!(rows,(a,w,8abs(x)+mask,add ? g : 10000,add ? dist : 10000))
        end
        for mode in (:A,:B,:C,:D,:E),dt in (0,16,32,64,128,256,384,512),actual in 0:1
            mode in (:A,:B) && dt>0 && continue
            v=filter(x->allowed163(mode,4,x[3]) && x[4+actual]>=dt,rows)
            base=maximum(first,v)
            now=maximum(x->x[2],v)
            frozen=extrema(x[2] for x in v if x[1]==base)
            println(io,join((i,kind,mode,dt,actual,base,now,frozen...),","))
        end
    end
    String(take!(io))
end
if abspath(PROGRAM_FILE)==@__FILE__
    batch170(study173,"E173","path,kind,mode,dt,actual,base,now,lo,hi")
end
