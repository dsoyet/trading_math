include("clock180.jl")
function groups180(q,r,sc,clock,h)
    dict=Dict{NTuple{5,Int},Vector{Int}}()
    for (l,s) in enumerate(sc)
        t=times180(q,r,s,clock,h)
        a=q[1]!=0
        b=q[1]!=q[2]
        key=(s.quoteNow,a*t[1],b*t[2],a*price180(t[1],s.time,s.y),b*price180(t[2],s.time,s.y))
        push!(get!(dict,key,Int[]),l)
    end
    collect(values(dict))
end
function metrics180(ids,a,m,sc,clock,h)
    bad=illegal=loss=0
    dd=0//1
    value=bad174
    for (l,s) in enumerate(sc)
        q=plans174[ids[l]]
        t=times180(q,roles180(q),s,clock,h)
        x=cash180(q,s,t,flags180(q,fillmarks180(s,t),s.side))
        value=min(value,x.g)
        dd=max(dd,dd180(q,s,t,a))
        loss=max(loss,200-a[2]-x.low)
        bad+=!ok180(x,a)
        illegal+=iszero(x.mask & bit180(m))
    end
    (value,numerator(dd),denominator(dd),loss,bad,illegal)
end
function run180(name,h,k,accounts)
    sc=scenarios180(name,h,k)
    clock=name==:shock ? main180 : old180
    n=length(sc)
    M=length(modes180)
    A=length(accounts)
    fixed=ones(Int,M,A)
    fv=zeros(Int,M,A)
    val=fill(-bad174,M,A)
    chosen=ones(Int,n,M,A)
    caches=Dict{NTuple{7,Int},Tuple{Vector{Tuple{NTuple{5,Int},Int}},Vector{Int}}}()
    for pre in 0:24
        ids=125pre+1:125pre+125
        q=plans174[first(ids)]
        groups=groups180(q,roles180(q),sc,clock,h)
        G=length(groups)
        w=fill(-bad174,M,A,G)
        opt=ones(Int,M,A,G)
        for j in ids
            q=plans174[j]
            r=roles180(q)
            code=h in (:joint,:turn,:ind) ? ntuple(i->0,7) : h==:learn ?
                (something(findfirst(!iszero,q),6),0,0,0,0,0,0) : (0,r...)
            gvals,index=get!(caches,code) do
                data=[(fillmarks180(s,times180(q,r,s,clock,h)),s.side) for s in sc]
                gs=unique(data)
                ix=Dict(y=>i for (i,y) in enumerate(gs))
                gs,[ix[y] for y in data]
            end
            flags=[flags180(q,y,s) for (y,s) in gvals]
            allsc=high180
            for (g,ls) in enumerate(groups)
                tmp=high180
                for l in ls
                    s=sc[l]
                    t=times180(q,r,s,clock,h)
                    tmp=merge180(tmp,cash180(q,s,t,flags[index[l]]))
                end
                allsc=merge180(allsc,tmp)
                for a in 1:A
                    ok180(tmp,accounts[a]) || continue
                    mask=tmp.mask
                    while mask!=0
                        m=trailing_zeros(mask)+1
                        if rank180(tmp.g,j)>rank180(w[m,a,g],opt[m,a,g])
                            w[m,a,g]=tmp.g
                            opt[m,a,g]=j
                        end
                        mask &= mask-1
                    end
                end
            end
            for a in 1:A
                ok180(allsc,accounts[a]) || continue
                for m in 1:M
                    allsc.mask & bit180(m)==0 && continue
                    if rank180(allsc.g,j)>rank180(fv[m,a],fixed[m,a])
                        fv[m,a]=allsc.g
                        fixed[m,a]=j
                    end
                end
            end
        end
        for a in 1:A,m in 1:M
            v=minimum(view(w,m,a,:))
            if v>val[m,a]
                val[m,a]=v
                for (g,ls) in enumerate(groups),l in ls
                    chosen[l,m,a]=opt[m,a,g]
                end
            end
        end
    end
    @assert all(val.>=fv)
    (sc,clock,fixed,fv,val,chosen)
end
const head180="sample,kind,K,account,e,peak,mode,n,base,baseid,frozen,fddN,fddD,floss,breaches,illegal,fixed,id,ddN,ddD,loss,feedback,bddN,bddD,bloss,fCost,bCost,fMust,bMust"
# 1, 2 and 4 flag strict necessity at 100, 99 and 95% of the free value.
function must180(value,restricted)
    sum((1<<(i-1))*(100restricted<l*value) for (i,l) in enumerate((100,99,95)))
end
function sample180(name,h,k,accounts,baseline)
    sc,clock,fixed,fv,val,chosen=run180(name,h,k,accounts)
    _,_,f,b,_,_=baseline
    io=IOBuffer()
    for (a,acct) in enumerate(accounts),(m,mode) in enumerate(modes180)
        name!=:shock && m in (8,9,10,11,12) && continue
        frozen=metrics180(fill(f[m,a],length(sc)),acct,m,sc,clock,h)
        now=metrics180(fill(fixed[m,a],length(sc)),acct,m,sc,clock,h)
        fb=metrics180(view(chosen,:,m,a),acct,m,sc,clock,h)
        @assert now[1]==fv[m,a] && fb[1]==val[m,a] && now[5]==now[6]==fb[5]==fb[6]==0
        @assert acct[1]!=:P || 5now[2]<=now[3] && 5fb[2]<=fb[3]
        println(io,join((name,h,k,acct...,mode,length(sc),b[m,a],f[m,a],frozen...,
            now[1],fixed[m,a],now[2:4]...,fb[1:4]...,fv[6,a]-fv[m,a],val[6,a]-val[m,a],
            must180(fv[6,a],fv[m,a]),must180(val[6,a],val[m,a])),","))
    end
    String(take!(io))
end
function batch180()
    names=(:shock,:wave,:rally,:fork,:dip,:bounce)
    bases=Dict(s=>run180(s,:joint,0,ac180) for s in names)
    jobs=[(s,h,k) for s in names for h in kinds180 for k in ks180 if
          (k!=0 || h==:joint) && (s==:shock || (h!=:turn && k in (0,32,64)))]
    rows=fill("",length(jobs))
    Threads.@threads for i in eachindex(jobs)
        s,h,k=jobs[i]
        a=s==:shock ? ac180 : ac180[1:3]
        rows[i]=sample180(s,h,k,a,bases[s])
    end
    head180*"\n"*join(rows)
end
if abspath(PROGRAM_FILE)==@__FILE__
    write(joinpath(@__DIR__,"../results/E180.csv"),batch180())
end
