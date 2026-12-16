isdefined(@__MODULE__,:ac180) || include("clock180.jl")
# One quote observed at 576-K. Only the sign of the movement since 512 is reported.
const fine180=(0,512,576,640,768,1024,1280)
function bands182(s)
    t=fine180
    r=diff([price180(u,s.time,s.y) for u in -32:1312])
    tab=fill(zero163,7,5,5,33)
    for i in 1:7,x in 0:2:8,y in 0:2:8
        w=inf163
        for k in 0:32
            for d in (-k,k)
                at=t[i]+32+d
                a=hold163(r,x,t[i],at)
                b=i==7 ? zero163 : hold163(r,y,at,t[i+1])
                w=worst163(w,cat163(cat163(a,one163(-abs(y-x))),b))
            end
            tab[i,1+x÷2,1+y÷2,k+1]=w
        end
    end
    tab
end
function batch182()
    sides=scenarios180(:shock,:ind,0)
    tables=bands182.(sides)
    io=IOBuffer()
    println(io,"K,account,e,peak,fixed,fixedBan,feedback,ban,skipDown,skipUp")
    for k in 0:4:32
        @assert price180(576-k,sides[1].time,sides[1].y)<40<price180(576-k,sides[2].time,sides[2].y)
        v=fill(-bad174,25,2,2,length(ac180))
        fixed=zeros(Int,2,length(ac180))
        for n in 0:15624
            q=ntuple(i->2mod(div(n,5^(6-i)),5),6)
            a,b,c,d=q[1:4]
            event=(a>b && max(c,d)>b) || (b>c && d>c)
            scores=ntuple(2) do u
                w=zero163
                old=0
                for i in 1:7
                    y=i==7 ? 0 : q[i]
                    w=cat163(w,tables[u][i,1+div(old,2),1+div(y,2),1+k])
                    old=y
                end
                w
            end
            for (idx,acct) in enumerate(ac180)
                pair=ntuple(u->good163(scores[u],acct) ? scores[u].g : -bad174,2)
                for h in 1:(event ? 1 : 2)
                    fixed[h,idx]=max(fixed[h,idx],minimum(pair))
                    for side in 1:2
                        j=cld(n+1,625)
                        v[j,side,h,idx]=max(v[j,side,h,idx],pair[side])
                    end
                end
            end
        end
        for (i,a) in enumerate(ac180)
            best(l,r)=maximum(min(v[j,1,l,i],v[j,2,r,i]) for j in 1:25)
            println(io,join((k,a...,fixed[:,i]...,best(1,1),best(2,2),best(2,1),best(1,2)),","))
        end
    end
    String(take!(io))
end
if abspath(PROGRAM_FILE)==@__FILE__
    write(joinpath(@__DIR__,"../results/E182.csv"),batch182())
end
