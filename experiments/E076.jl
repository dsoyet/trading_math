include("phase3.jl")
include("read3.jl")
include("../src/ticketclock.jl")
include("../src/ticketaccount.jl")
function d049(i,side)
    z=randn(Xoshiro(4910000+i),34)
    for t=2:length(z)
        z[t]=.6z[t-1]+.8z[t]
    end
    x=round.(Int,3z)
    x[2:2:end].*=side
    x
end
function direct76(x,kind,ts)
    E=timing(1,kind)
    worst=typemax(Int)
    amount=pct=lev=true
    function extend(i,e,peak)
        if i>length(ts)
            worst=min(worst,e-50)
            return
        end
        t=ts[i]
        for (a,b) in E
            inc=[-1;2t.side*x[t.a+2+a:t.b+1+b];-1]
            levels=e .+ cumsum(inc)
            peaks=accumulate(max,[peak;levels])[2:end]
            amount &= maximum(peaks-levels)<=5
            pct &= all(10levels.>=9peaks)
            lev &= minimum(levels[1:end-1])>=40
            extend(i+1,last(levels),last(peaks))
        end
    end
    extend(1,50,50)
    worst,(true,amount,pct,pct&&lev)
end
function small76(x,kind)
    book=accountbook(x,kind)
    best=zeros(Int,4,2)
    ts=Ticket[]
    function step(t)
        w,ok=direct76(x,kind,ts)
        for j=1:4,l=1:2
            ok[j] && (l==2 || all(o->o.b-o.a<=4,ts)) && (best[j,l]=max(best[j,l],w))
        end
        for o in book.B.tickets
            o.a>=t || continue
            push!(ts,o)
            step(o.b+book.B.gap)
            pop!(ts)
        end
    end
    step(0)
    for j=1:4,l=1:2
        @assert best[j,l]==accountvalue(book,j-1,l==1 ? 4 : 7).best
    end
end
function run76()
    rs=NamedTuple[]
    for i=1:48,side in (-1,1),rev=0:1,kind in (:entry,:exit,:joint,:independent)
        now()<limit3 || return
        x=d049(i,side)
        rev==1 && reverse!(x)
        i<=8 && rev==0 && small76(x[1:9],kind)
        book=accountbook(x,kind)
        for mode=0:3,cap in (4,32)
            z=accountvalue(book,mode,cap)
            single=accountvalue(book,mode,cap;one=true).best
            @assert single<=z.best
            push!(rs,(;i,side,rev,kind,mode,cap,z.best,single,z.width,plan=ticketword(z.chosen)))
        end
    end
    write3("E076.csv",rs)
end
abspath(PROGRAM_FILE)==(@__FILE__) && run76()
