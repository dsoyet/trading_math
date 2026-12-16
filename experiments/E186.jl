include("E181.jl")
# Given the second fill, later first entry at a weakly higher price is dominated.
# Keep only componentwise minimal (terminal gain, 5*gain-4*peak) prefix pairs.
function fronts186(s,k,a,b,favorable=false)
    r=diff([price180(u,s.time,s.y) for u in -64:1344])
    ret=Cash163[]
    first=cat163(one163(-a),hold163(r,a,favorable ? 64 : 64+k,512))
    for d in -k:k
        j=576+d
        pre=cat163(first,cat163(hold163(r,a,512,j),cat163(one163(-abs(a-b)),hold163(r,b,j,640))))
        push!(ret,pre)
    end
    if favorable
        upper=Cash163[]
        for x in sort(ret,by=x->(x.g,x.f),rev=true)
            (isempty(upper) || last(upper).f<x.f) && push!(upper,x)
        end
        return upper
    end
    minimal=Cash163[]
    for x in sort(ret,by=x->(x.g,x.f))
        (isempty(minimal) || last(minimal).f>x.f) && push!(minimal,x)
    end
    worst=reduce(worst163,ret)
    # Keep worst historical slacks even if another prefix dominates for the future.
    [Cash163(x.g,worst.a,worst.b,x.f) for x in minimal]
end
function batch186()
    sc=scenarios180(:shock,:ind,0)
    bands=bands181.(sc)
    io=IOBuffer()
    println(io,"K,account,e,peak,mode,feedback,cost,must")
    modes=(1,2,3,4,6,7,8,9,10,11)
    flags=[flags180(q,s.gates,s.side) for q in plans174,s in sc]
    for k in 0:64
        best=fill(-bad174,16,length(ac180))
        escape=fill(-bad174,length(ac180))
        for prefix in 0:24
            ids=125prefix+1:125prefix+125
            a,b=plans174[first(ids)][1:2]
            guarantee=fill(bad174,size(best))
            possible=fill(-bad174,length(ac180))
            for side in 1:2
                suffix=[ind181(plans174[j],nothing,:ind,k,bands[side],3) for j in ids]
                # One attainable history where the nominal quick buyback is omitted.
                for x in fronts186(sc[side],k,a,b,true),(l,j) in enumerate(ids)
                    flags[j,side]&bit180(8)!=0 || continue
                    cash=cat163(x,suffix[l])
                    for (idx,acct) in enumerate(ac180)
                        good163(cash,acct) && (possible[idx]=max(possible[idx],cash.g))
                    end
                end
                for x in fronts186(sc[side],k,a,b)
                    values=fill(-bad174,size(best))
                    for (l,j) in enumerate(ids)
                        cash=cat163(x,suffix[l])
                        for (idx,acct) in enumerate(ac180)
                            good163(cash,acct) || continue
                            for m in modes
                                flags[j,side]&bit180(m)!=0 || continue
                                values[m,idx]=max(values[m,idx],cash.g)
                            end
                        end
                    end
                    guarantee.=min.(guarantee,values)
                end
            end
            best.=max.(best,guarantee)
            escape.=max.(escape,min.(possible,guarantee[6,:]))
        end
        for (idx,acct) in enumerate(ac180)
            v=escape[idx]
            println(io,join((k,acct...,:oneAvoid,v,best[6,idx]-v,must181(best[6,idx],v)),","))
        end
        for (idx,acct) in enumerate(ac180),m in modes
            v=best[m,idx]
            println(io,join((k,acct...,modes180[m],v,best[6,idx]-v,must181(best[6,idx],v)),","))
        end
    end
    String(take!(io))
end
if abspath(PROGRAM_FILE)==@__FILE__
    write(joinpath(@__DIR__,"../results/E186.csv"),batch186())
end
