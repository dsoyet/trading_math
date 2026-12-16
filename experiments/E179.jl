include("E178.jl")
# Independent tick-at-turns audit of the matched two-branch example.
function trial179(q,u,z,d,e)
    equity=peak=e
    old=0
    for (i,r) in enumerate((40,u÷2,u÷2,28-u,8,8,0))
        y=i==7 ? 0 : q[i]
        equity-=abs(y-old)
        for gain in (0,r*y)
            equity+=gain
            peak=max(peak,equity)
            floorref=z==:P ? peak : 200
            100equity<(100-d)*floorref && return -bad174
        end
        old=y
    end
    equity-e
end
function study179(z,d,e,fine)
    # 512, 576 and 640 are the three candidate adjustment dates.
    scores=fill(-bad174,25,2,2)
    fixed=avoid=-bad174
    for n in 0:15624
        q=ntuple(i->2mod(div(n,5^(6-i)),5),6)
        a,b,c,h=q[1:4]
        !fine && b!=c && continue
        v=(a>b && max(c,h)>b) || (b>c && h>c)
        vals=(trial179(q,-32,z,d,e),trial179(q,4,z,d,e))
        fixed=max(fixed,minimum(vals))
        v || (avoid=max(avoid,minimum(vals)))
        for i in 1:2
            j=cld(n+1,625)
            scores[j,i,1]=max(scores[j,i,1],vals[i])
            v || (scores[j,i,2]=max(scores[j,i,2],vals[i]))
        end
    end
    best(l,r)=maximum(min(scores[j,1,l],scores[j,2,r]) for j in 1:25)
    (best(1,1),best(2,2),best(2,1),best(1,2),fixed,avoid)
end
function batch179()
    io=IOBuffer()
    println(io,"account,D,e,fine,best,avoid,skipDown,skipUp,fixed,fixedAvoid")
    for z in (:P,:R),d in (10,20,30,40,50,60),e in (200,400,968),f in (false,true)
        e!=200 && d!=20 && continue
        println(io,join((z,d,e,Int(f),study179(z,d,e,f)...),","))
    end
    String(take!(io))
end
if abspath(PROGRAM_FILE)==@__FILE__
    write(joinpath(@__DIR__,"../results/E179.csv"),batch179())
end
