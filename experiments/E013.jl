include("../src/data.jl")
using Dates
const labels=("P001","P002","P003","P004a","P004b","P006","P006L","P007","P008","P010","P011","P011full","P012")
const NA=2
const dest=joinpath(out,"phase2")
# q units of half a contract, payoffs in eighths.
function evaluate(r,q)
    tv=trades=w=l=winT=lossT=winP=lossP=0
    trend=noadd=right=left=long=short=fixed=full=stop=true
    i=1
    while i<=7
        if q[i]==0
            i+=1
            continue
        end
        trades+=1
        s=sign(q[i])
        right &= s*r[i]>0
        left &= s*r[i]<0
        j=i
        a=b=old=volume=gross=0
        while j<=7 && sign(q[j])==s
            v=abs(q[j])
            if j>i
                stop &= gross> -12
                fixed &= old==v
                if old<v
                    noadd &= a>=0
                    b=0
                elseif old>v
                    a=b
                    b=0
                end
            end
            full &= v==2
            trend &= s*r[j]>0
            a+=s*r[j+1]
            v==2 && (b+=s*r[j+1])
            volume+=abs(v-old)
            old=v
            gross+=4q[j]*r[j+1]
            j+=1
        end
        volume+=old
        tv+=volume
        net=gross-volume
        long &= j-i>=2
        short &= j-i<=2
        if net>0
            w+=1
            winP+=net
            winT+=j-i
        elseif net<0
            l+=1
            lossP-=net
            lossT+=j-i
        end
        i=j
    end
    flags=(trend,w*l==0 ? NA : Int(winT*l>lossT*w),noadd,
        w*l==0 ? NA : Int(winP*l>=2lossP*w),trades==0 ? NA : Int(5w>=3trades),
        right,left,long,trades<=2,short,fixed,full,stop)
    @assert tv==abs(q[1])+sum(abs(q[t]-q[t-1]) for t=2:7)+abs(q[7])
    @assert winP-lossP==4sum(q[t]*r[t+1] for t=1:7)-tv
    mn=typemax(Int)
    dd=true
    orig=0
    for k=-1:1
        peak=cash=200
        prev=0
        for t=1:7
            cash-=abs(q[t]-prev)
            dd &= 10cash>=9peak
            cash+=4q[t]*r[t+1+k]
            peak=max(cash,peak)
            dd &= 10cash>=9peak
            prev=q[t]
        end
        cash-=abs(prev)
        dd &= 10cash>=9peak
        mn=min(mn,cash-200)
        k==0 && (orig=cash-200)
    end
    flags,tv,orig,mn,dd
end
function process(i)
    seed=1210000+i
    r=rand(Xoshiro(seed),[-4,-3,-2,-1,1,2,3,4],9)
    best=fill(-10000,4,length(labels),3)
    wit=fill(ntuple(_->0,7),size(best))
    opt=fill(-10000,4)
    counts=zeros(Int,4)
    bytv=fill(-10000,4,29)
    feasible=zeros(Int,4)
    for q in Iterators.product(ntuple(_->-2:2,7)...)
        flags,tv,orig,mn,dd=evaluate(r,q)
        for p=1:4
            (p==3 && !dd || p==4 && !flags[8]) && continue
            score=p==1 ? orig : mn
            feasible[p]+=1
            if score>opt[p]
                opt[p]=score
                counts[p]=1
            elseif score==opt[p]
                counts[p]+=1
            end
            bytv[p,tv+1]=max(bytv[p,tv+1],score)
            for j in eachindex(labels)
                a=flags[j]+1
                if score>best[p,j,a]
                    best[p,j,a]=score
                    wit[p,j,a]=q
                end
            end
        end
    end
    result=String[]
    for (p,variant) in enumerate(("original","shift","dd","hold"))
        v=opt[p]
        range=Float64[]
        for alpha in (1000,999,990,950,900)
            ids=findall(x->1000x>=alpha*v,bytv[p,:])
            append!(range,[(minimum(ids)-1)/2,(maximum(ids)-1)/2])
        end
        for (j,name) in enumerate(labels)
            vals=best[p,j,:]
            @assert maximum(vals)==v
            v==0 && fill!(range,NaN)
            code=[vals[a]==-10000 ? "NA" : join(wit[p,j,a].+2) for a=1:3]
            push!(result,join((i,seed,join(r,":"),variant,feasible[p],counts[p],v,name,
                (x== -10000 ? "NA" : string(x) for x in vals)...,code...,range...),','))
        end
    end
    result
end
function batch()
    file=joinpath(dest,"E013.csv")
    hdr="i,seed,path,variant,feasible,count,V,rule,no,yes,undefined,qno,qyes,qundefined,min100,max100,min999,max999,min99,max99,min95,max95,min90,max90"
    lines=isfile(file) ? readlines(file) : [hdr]
    for i=1:32
        any(startswith("$i,"),lines) && continue
        now()<DateTime(2026,12,14,4) || break
        append!(lines,process(i))
        atomic(io->foreach(s->println(io,s),lines),file)
    end
end
batch()
