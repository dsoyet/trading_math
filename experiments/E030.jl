include("tables.jl")
using Dates
function stats30(q,r)
    j=0
    pay=zeros(Int,7)
    len=zeros(Int,7)
    for t=1:7
        q[t]==0 && continue
        a=t==1 ? 0 : q[t-1]
        b=t==7 ? 0 : q[t+1]
        a*q[t]<=0 && (j+=1)
        len[j]+=1
        pay[j]+=4q[t]*r[t+1]-(q[t]*a<=0 ? abs(q[t]) : abs(q[t]-a))-(q[t]*b<=0 ? abs(q[t]) : 0)
    end
    w=count(>(0),pay); l=count(<(0),pay)
    wp=sum(max.(pay,0)); lp=-sum(min.(pay,0))
    wt=sum(len[pay.>0]); lt=sum(len[pay.<0])
    @assert sum(pay)==4sum(q.*Tuple(r[2:8]))-sum(abs,diff([0,q...,0]))
    ((sum(q)//14,sum(len)//j,w//j,w*l==0 ? nothing : wp*l//(lp*w),w*l==0 ? nothing : wt//w-lt//l),sum(pay))
end
function run30(i,ref)
    entry=filter(x->x.i==i && x.rule=="P001",ref)
    r=parse.(Int,split(first(entry).path,":"))
    al=(1000,999,990,950,900)
    results=String[]
    qs=NTuple{7,Int}[]
    scores=NTuple{4,Int}[]
    start=time()
    for q in Iterators.product(ntuple(_->-2:2,7)...)
        fee=abs.(diff([0,q...,0]))
        vals=ntuple(3) do a
            gains=4 .* collect(q).*r[a:a+6]
            eq=[200;200 .+ cumsum([vec(permutedims(hcat(-fee[1:7],gains)));-fee[end]])]
            (last(eq)-200,all(10 .* eq .>= 9 .* accumulate(max,eq)))
        end
        robust=minimum(first,vals)
        hold=all(t->q[t]==0 || t>1 && q[t-1]*q[t]>0 || t<7 && q[t+1]*q[t]>0,1:7)
        push!(scores,(vals[2][1],robust,all(last,vals) ? robust : -10000,hold ? robust : -10000))
        push!(qs,q)
    end
    for p=1:4
        row=entry[p]
        v=maximum(z->z[p],scores)
        @assert v==row.V && count(z->z[p]==v,scores)==row.count && count(z->z[p]>-10000,scores)==row.feasible
        v>0 || continue
        for a in al
            ids=findall(z->1000z[p]>=a*v,scores)
            stats=map(ids) do idx
                s,net=stats30(qs[idx],r)
                @assert scores[idx][1]==net
                s
            end
            for (m,metric) in enumerate(("direction","holding","winrate","payoff","durationDiff"))
                valid=findall(z->z[m]!==nothing,stats)
                lo=hi=lowQ=highQ="missing"
                if !isempty(valid)
                    l=argmin(j->stats[j][m],valid)
                    h=argmax(j->stats[j][m],valid)
                    lo=Float64(stats[l][m]); hi=Float64(stats[h][m])
                    lowQ="q"*join(qs[ids[l]].+2); highQ="q"*join(qs[ids[h]].+2)
                end
                undefined=findfirst(z->z[m]===nothing,stats)
                uQ=isnothing(undefined) ? "missing" : "q"*join(qs[ids[undefined]].+2)
                push!(results,join((i,row.variant,v,a,length(ids),metric,length(valid),lo,hi,lowQ,highQ,uQ,time()-start),','))
            end
        end
    end
    results
end
function main30()
    file=joinpath(phase,"E030.csv")
    lines=isfile(file) ? readlines(file) : ["i,variant,V,alpha,count,metric,defined,min,max,lowQ,highQ,undefinedQ,elapsed"]
    ref=table("E013.csv")
    for i=1:32
        now()<DateTime(2026,12,14,4) || break
        any(startswith("$i,"),lines) && continue
        append!(lines,run30(i,ref))
        atomic(io->foreach(s->println(io,s),lines),file)
    end
end
main30()
