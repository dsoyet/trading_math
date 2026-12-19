include("E209.jl")
const act213=((0,1),(0,3),(2,1),(2,3))
function feedback213(B,j;N=32,fixed=nothing,nowait=false)
    v=zeros(BigInt,N+1,2,B+1)
    policy=zeros(Int,size(v))
    for n in 1:N, i in 1:2, d in 0:B
        for (a,(w,l)) in enumerate(act213)
            h=n-w-l
            (h<0 || d+l>B || (nowait && w>0)) && continue
            !isnothing(fixed) && fixed[n+1,i,d+1]!=a && continue
            b=i==1 ? 8 : 24
            p=w==0 ? b : b-j*(i==1 ? 1 : 4)
            value=((64-p)*(l*big(64)^h+v[h+1,1,max(0,d-l)+1])+
                    p*(-l*big(64)^h+v[h+1,2,d+l+1]))*big(64)^(w+l-1)
            if !isnothing(fixed) || value>v[n+1,i,d+1]
                v[n+1,i,d+1]=value
                policy[n+1,i,d+1]=a
            end
        end
    end
    (;num=v[end,1,1],policy)
end
function curve213()
    io=IOBuffer()
    line209(io,"B,recoveryQuarter,frozen,V,noWait,cost,numFrozen,numV,numNoWait")
    for b in (4,8)
        fixed=feedback213(b,4).policy
        for j=0:4
            a=feedback213(b,j;fixed).num
            v=feedback213(b,j).num
            z=feedback213(b,j;nowait=true).num
            @assert v>=max(a,z)
            line209(io,b,j,(fmt209(Float64(t//big(64)^32)) for t in (a,v,z,v-z))...,a,v,z)
        end
    end
    String(take!(io))
end

function single214(x)
    rows=NamedTuple[]
    for a in 2:6, b in a+1:7, q in (-2,-1,1,2)
        loss=findfirst(<(0),q.*cumsum(x[a:b-1]))
        stop=isnothing(loss) || loss==b-a
        p=Plan((a,b,q),[a<=t<b ? q : 0 for t=1:7])
        push!(rows,(;p,stop,active=stop && !isnothing(loss),len=b-a))
    end
    push!(rows,(p=Plan(:cash,zeros(7)),stop=true,active=false,len=0))
    rows
end
function curve214()
    io=IOBuffer()
    line209(io,"id,leverage,mode,V,obey,active,minLen,maxLen,frozen,rejected,risky,held95")
    xs=Legacy154.artificial()
    for id in ids212, lev in (3,5,8,Inf)
        x=xs[id]
        pool=single214(x)
        h=Rules(capital=40,cap=2,fee=0,dd=.2,leverage=lev)
        frozen=Int[]
        target=0.
        for k in (:base,:entry,:exit,:shift)
            ops=k==:base ? Shock[] : [Shock(k,[0=>1,1=>1])]
            stats=[simulate(x,h,r.p,ops).rows for r in pool]
            bad=[any(r->!isempty(r.errors),s) for s in stats]
            risk=[any(r->isempty(r.errors) && r.risk,s) for s in stats]
            vals=[bad[i] || risk[i] ? -Inf : minimum(r.profit for r in stats[i]) for i in eachindex(pool)]
            v=maximum(vals)
            ids=findall(==(v),vals)
            if k==:base
                frozen=ids
                target=.95v
            end
            best(f)=maximum((vals[i] for i in eachindex(pool) if f(pool[i]));init=-Inf)
            lens=[pool[i].len for i in ids]
            line209(io,id,lev,k,v,best(r->r.stop),best(r->r.active),extrema(lens)...,
                    length(frozen),sum(bad[frozen]),sum(risk[frozen]),count(>=(target),vals[frozen]))
        end
    end
    String(take!(io))
end
function curve215(data=curve211())
    io=IOBuffer()
    line209(io,"group,left,right,optimal,intercept,slope")
    rows=split.(split(chomp(data),'\n')[2:end],',')
    for g in unique(r[1] for r in rows)
        lines=[("cash",0.,0.)]
        for side in ("L","R"), kind in ("one","short","two","up","down")
            val(m)=parse(Float64,only(filter(r->r[1]==g && r[2]==side && r[3]==m,rows))[8])
            a,b=kind=="one" ? (val("base"),val("shift5")) : (val(kind*"0"),val(kind*"5"))
            push!(lines,(side*kind,a,b-a))
        end
        cuts=[0.,1.]
        for (_,a,b) in lines, (_,c,d) in lines
            b==d && continue
            z=(c-a)/(b-d)
            0<z<1 && push!(cuts,z)
        end
        sort!(unique!(cuts))
        winner(z)=argmax(t->t[2]+z*t[3],lines)
        left=0.
        for i in 2:length(cuts)
            t=winner((cuts[i-1]+cuts[i])/2)
            i<length(cuts) && t==winner((cuts[i]+cuts[i+1])/2) && continue
            line209(io,g,fmt209(left),fmt209(cuts[i]),t[1],fmt209(t[2]),fmt209(t[3]))
            left=cuts[i]
        end
    end
    String(take!(io))
end
function curve216(data=curve211())
    io=IOBuffer()
    line209(io,"group,side,rule,z,p,min,independent,max")
    rows=split.(split(chomp(data),'\n')[2:end],',')
    for g in unique(r[1] for r in rows), side in ("L","R"), rule in ("one","up")
        getrow(m)=only(filter(r->r[1]==g && r[2]==side && r[3]==m,rows))
        a,b=rule=="one" ? (getrow("base"),getrow("shift5")) : (getrow("up0"),getrow("up5"))
        @assert a[10]==b[10]
        fee=parse(Float64,a[10])
        x,y=parse(Float64,a[8])+fee,parse(Float64,b[8])+fee
        for z in (.25,.5,.75), p in (0.,.1,.2,.5)
            ev(t)=(1-z-2(p-t))*x+(z-2t)*y-fee
            lo,hi=extrema(ev.((max(0.,z+p-1),min(z,p))))
            line209(io,g,side,rule,z,p,fmt209(lo),fmt209(ev(z*p)),fmt209(hi))
        end
    end
    String(take!(io))
end
if abspath(PROGRAM_FILE)==@__FILE__
    for (i,f) in enumerate((curve213,curve214,curve215,curve216))
        write(joinpath(out,"E$(212+i).csv"),f())
    end
end
