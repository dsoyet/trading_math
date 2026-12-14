# Independent generation of all schedules, then all clocks, with no account DP.
include("phase3.jl")
include("read3.jl")
function check81()
    found=last(rows3("E081-search.csv"))
    @assert (found.i,found.L,found.D,found.lo,found.hi,found.V)==(171131,47,6,3,8,8)
    x=rand(Xoshiro(5110000+found.i),-3:3,14)
    @assert x==[2,-2,-1,-2,-1,-2,2,-1,2,-3,-1,2,0,-1]
    ts=[(a,b,s) for a=0:9 for b=a+3:12 for s in (-1,1)]
    plans=Tuple[()]
    for t in ts
        push!(plans,(t,))
        for u in ts
            t[2]+2<=u[1] && push!(plans,(t,u))
        end
    end
    function replay(q)
        minbal=50
        drop=0
        gain=typemax(Int)
        for shifts in Iterators.product(fill(-1:1,length(q))...)
            cash=peak=50
            for ((a,b,s),j) in zip(q,shifts)
                cash-=1
                minbal=min(minbal,cash)
                drop=max(drop,peak-cash)
                for t=a+2+j:b+1+j
                    cash+=2s*x[t]
                    peak=max(peak,cash)
                    drop=max(drop,peak-cash)
                    minbal=min(minbal,cash)
                end
                cash-=1
                drop=max(drop,peak-cash)
            end
            gain=min(gain,cash-50)
        end
        gap=length(q)<2 ? 100 : q[2][1]-q[1][2]
        dur=maximum(t->t[2]-t[1],q;init=0)
        mask=(minbal>=47)+2(drop<=6)+4(gap>=4)+8(dur<=8)
        (;mask,gain,minbal,drop,gap,dur)
    end
    records=replay.(plans)
    rows=rows3("E081.csv")
    @assert [r.mask for r in rows]==0:15
    println("plans ",length(plans))
    for r in rows
        q=Tuple(Tuple(parse.(Int,split(t,':'))) for t in split(r.word,'|'))
        w=replay(q)
        vals=[z.gain for z in records if z.mask&r.mask==r.mask]
        @assert q in plans && w.mask&r.mask==r.mask
        @assert maximum(vals)==w.gain==r.lower==r.upper==(r.mask==15 ? 6 : 8)
        @assert (r.i,r.L,r.D,r.lo,r.hi,r.status)==(171131,47,6,3,8,"EXACT")
        r.mask in (7,11,13,14,15) && println(r.mask," ",r.word," ",w," count ",count(==(w.gain),vals))
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && check81()
