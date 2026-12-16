isdefined(@__MODULE__,:ac180) || include("clock180.jl")
# Exact Cartesian products through the E163 cash monoid. Frames never overlap.
function bands181(s)
    t=main180
    r=diff([price180(u,s.time,s.y) for u in -64:1344])
    tab=fill(zero163,6,5,5,65)
    for i in 1:6,x in 0:2:8,y in 0:2:8
        i==1 && x!=0 && continue
        i==6 && y!=0 && continue
        w=inf163
        for k in 0:64
            for d in (-k,k)
                at=t[i]+64+d
                a=hold163(r,x,t[i],at)
                b=i==6 ? zero163 : hold163(r,y,at,t[i+1])
                w=worst163(w,cat163(cat163(a,one163(-abs(y-x))),b))
            end
            tab[i,1+x÷2,1+y÷2,k+1]=w
        end
    end
    tab
end
function ind181(q,r,h,k,b,start=1)
    w=zero163
    old=start==1 ? 0 : q[start-1]
    for i in start:6
        y=i==6 ? 0 : q[i]
        u=h==:learn ? k÷2^max(0,i-something(findfirst(!iszero,q),6)) : h==:ind || h==:cut && r[i]==1 || h==:restore && r[i]==2 ? k : 0
        w=cat163(w,b[i,old÷2+1,y÷2+1,u+1])
        old=y
    end
    w
end
const ids181=(1,2,3,4,6,7,8,9)
function batch181()
    sc=scenarios180(:shock,:ind,0)
    b1,b2=bands181.(sc)
    flags=[flags180(q,sc[1].gates,1) for q in plans174]
    roles=roles180.(plans174)
    io=IOBuffer()
    println(io,"kind,K,account,e,peak,mode,fixed,plan,base,frozen,safe,cost,must")
    for h in (:ind,:learn,:cut,:restore,:joint,:turn)
        base=ones(Int,length(modes180),length(ac180))
        orig=fill(0,size(base))
        table=fill(inf163,length(plans174))
        for k in 0:64
            v=zeros(Int,size(base))
            pick=ones(Int,size(base))
            scenes=h in (:joint,:turn) ? filter(s->abs(h==:turn ? s.turn : s.d[1])==k,scenarios180(:shock,h,k)) : Scene180[]
            for (j,q) in enumerate(plans174)
                if h in (:joint,:turn)
                    for s in scenes
                        t=times180(q,roles[j],s,main180,h)
                        x=cash180(q,s,t,0)
                        table[j]=worst163(table[j],Cash163(x.g,x.low,x.b,0))
                    end
                else
                    table[j]=worst163(ind181(q,roles[j],h,k,b1),ind181(q,roles[j],h,k,b2))
                end
                x=table[j]
                x.g<0 && continue
                for (a,acct) in enumerate(ac180)
                    good163(x,acct) || continue
                    for m in ids181
                        flags[j] & bit180(m)==0 && continue
                        if rank180(x.g,j)>rank180(v[m,a],pick[m,a])
                            v[m,a]=x.g
                            pick[m,a]=j
                        end
                    end
                end
            end
            if k==0
                base.=pick
                orig.=v
            end
            for (a,acct) in enumerate(ac180),m in ids181
                f=table[base[m,a]]
                println(io,join((h,k,acct...,modes180[m],v[m,a],pick[m,a],orig[m,a],f.g,
                    Int(good163(f,acct)),v[6,a]-v[m,a],must181(v[6,a],v[m,a])),","))
            end
        end
    end
    String(take!(io))
end
must181(x,y)=(y<x)+2*(100y<99x)+4*(100y<95x)
if abspath(PROGRAM_FILE)==@__FILE__
    write(joinpath(@__DIR__,"../results/E181.csv"),batch181())
end
