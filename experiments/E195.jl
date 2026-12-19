include("E192.jl")

# Upper envelope of all achievable lines. Endpoints in units of 1/(scale*16384).
function envelope195(kind,k,d,h,rule)
    w=prior191(kind)
    divby=gcd(3603600,gcd(w))
    scale=3603600÷divby
    alt=w.÷divby
    p=distribution192()*scale
    gap=rule==:two ? 2 : rule in (:three,:both) ? 3 : 0
    space=rule in (:price,:both) ? 8 : 0
    value(a,b)=solve192(Case192(;d,h,k,gap,space,add=rule!=:once,
                                actual=heap192(a),belief=heap192(b)))
    l=value(alt,p)
    r=value(p,alt)
    left=(l.obj,l.high)
    right=(r.high,r.obj)
    function hull(f,g)
        f==g && return [f]
        @assert f[1]>g[1] && g[2]>f[2]
        a=f[1]-g[1]
        b=g[2]-f[2]
        z=value(p,b*p+a*alt)
        @assert z.obj>=b*f[1]+a*f[2]
        z.obj==b*f[1]+a*f[2] && return [f,g]
        m=(z.high,(z.obj-b*z.high)÷a)
        @assert b*m[1]+a*m[2]==z.obj
        vcat(hull(f,m)[1:end-1],hull(m,g))
    end
    scale,hull(left,right),r.low
end
function evidence195()
    io=IOBuffer()
    println(io,"K,D,H,rule,error,scale,left,right,trueMass,otherScaled,endMin")
    for k in 0:1,d in (0,4),h in (3,6),rule in (:free,:once,:two,:three,:price,:both),
        kind in (:wrong,:early,:late,:large,:small)
        scale,lines,lastmin=envelope195(kind,k,d,h,rule)
        left=0//1
        for (i,f) in enumerate(lines)
            right=1//1
            if i<length(lines)
                g=lines[i+1]
                right=(f[1]-g[1])//(f[1]-g[1]+g[2]-f[2])
            end
            @assert right>left && f[1]%scale==lastmin%scale==0
            println(io,join((k,d,h,rule,kind,scale,left,right,f[1]÷scale,f[2],lastmin÷scale),","))
            left=right
        end
    end
    String(take!(io))
end

# Terminal lot: before the signal the first six contracts are locked.
# A vote is + with probability acc in good and 1-acc in bad.
function vote196(prior,acc,schedule,g,cost,adaptive)
    function rec(t,gp,bp)
        buy=((10-cost*t)//1,(-6-cost*t)//1,Int(10-cost*t>=6)//1,1//1)
        no=(0//1,0//1,0//1,0//1)
        ev(x)=gp*x[1]+bp*x[2]
        best=t>=g && ev(buy)>0 ? buy : no
        if t<4 && (adaptive || t<g)
            if schedule==:each || (schedule==:one && t==1)
                a=rec(t+1,gp*acc,bp*(1-acc))
                b=rec(t+1,gp*(1-acc),bp*acc)
                wait=ntuple(4) do j
                    r=isodd(j) ? acc : 1-acc
                    r*a[j]+(1-r)*b[j]
                end
            else
                wait=rec(t+1,gp,bp)
            end
            (t<g || ev(wait)>ev(best)) && return wait
        end
        best
    end
    v=rec(0,prior,1-prior)
    (prior*v[1]+(1-prior)*v[2],(v[1]+3v[2])/4,v[3]/4,v[4]*3/4)
end
function evidence196()
    io=IOBuffer()
    println(io,"prior,accuracy,updates,g,cost,adaptive,subjective,trueGain,hit,badBuy")
    for prior in (1//4,1//2,3//4),acc in (1//2,3//4,1//1),schedule in (:each,:one),
        g in 0:4,cost in 0:1,adaptive in (false,true)
        acc==1//2 && schedule==:one && continue
        v=vote196(prior,acc,schedule,g,cost,adaptive)
        println(io,join((prior,acc,schedule,g,cost,Int(adaptive),v...),","))
    end
    String(take!(io))
end

# A common sequence must pass the all-down branch and every intermediate peak.
function fixed197(c)
    best=-1
    function visit(states,q,t)
        m=sum(c.actual[j] for (j,x) in states if x[1]>=24;init=0)
        best=max(best,m)
        t==c.h && return
        for a in 1:(c.add ? 4 : q)
            next=Tuple{Int,Tuple{Int,Int}}[]
            for (j,x) in states,s in (-1,1)
                v=move192(x,q,a,s,c.k,c.b,c.pct)
                v[2]<0 && break
                push!(next,(2j+(s>0),v))
            end
            length(next)==2length(states) && visit(next,a,t+1)
        end
    end
    visit([(1,start192(-4-2c.d,c.b,c.pct))],1,0)
    best
end
function evidence197()
    io=IOBuffer()
    println(io,"D,K,pct,B,H,add,fixed,feedback,oracle")
    for d in (0,4,8,12),k in 0:1,pct in (false,true),b in (40,64),h in (3,6),add in (false,true)
        c=Case192(;d,k,pct,b,h,add)
        v=solve192(c)
        f=fixed197(c)
        @assert f<=v.obj<=prophet192(c,v)
        println(io,join((d,k,Int(pct),b,h,Int(add),f,v.obj,prophet192(c,v)),","))
    end
    String(take!(io))
end
if abspath(PROGRAM_FILE)==@__FILE__
    for (i,f) in enumerate((evidence195,evidence196,evidence197))
        write(joinpath(@__DIR__,"../results/E$(194+i).csv"),f())
    end
end
