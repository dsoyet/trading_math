# Entry187 v1. Units are two contracts per lot. Bit 0 is the first move.
const rules187=(:free,:once,:lossBan,:gainBan,:noTrim,:noRefill,:gap,:time,:price,:both,:adaptive)
const empty187=(0,0,0,0)
function choices187(rule,q,lots,p,last,age,trim)
    if rule in (:time,:price,:both)
        q==0 && return 1:1
        add=(rule==:price || age>=2) && (rule==:time || p<=last-4)
        a=min(4,q+add)
        return a:a
    end
    q==0 && return rule==:adaptive ? (1:1) : (1:4)
    f=q*p-sum(lots)
    stop=rule==:once || (rule==:lossBan && f<0) || (rule==:gainBan && f>0) ||
         (rule==:noRefill && trim) || (rule==:gap && age<2)
    0:(stop ? q : 4)
end
function fifo187(lots,q,a,p)
    ntuple(i->i>a ? 0 : i>q ? p : lots[i+max(0,q-a)],4)
end
cash187(z,q,a,s,k)=z+8s*a-4max(a-q,0)-2k*max(s*(a-q),0)
safe187(z,q,a,k,res)=min(z-4max(a-q,0),cash187(z,q,a,-1,k)-2res*a)>=-40
function weight187(h,n,b,fair)
    u=count_ones(n)
    fair && return 1
    (b>=0 ? 3^(1+u) : 0)+(b<=0 ? 3^(h-u) : 0)
end
den187(h,fair)=fair ? 2^h : 4^(h+1)

# Statistics: success, stressed success, stressed breach, early cap, oracle leaf mask.
# Oracle is a union over actions, even those unsafe on the opposite child.
plus187(x,y)=(x[1]+y[1],x[2]+y[2],x[3]+y[3],x[4]+y[4],x[5]|y[5])
const zero187=(0,0,0,0,UInt64(0))
struct Tree187
    h::Int
    k::Int
    right::Bool
    rule::Symbol
    reveal::Int
    fair::Bool
    target::Int
    belief::Vector{Int}
end
Tree187(h,k,r,m,u,f,g)=Tree187(h,k,r,m,u,f,g,Int[])
function solve187(c,t=0,n=0,p=0,lo=0,q=0,lots=empty187,z=0,w=0,
                  last=0,age=0,trim=false,cap=false,b=0,forced=-1)
    if t==c.h || (q==0 && age>0)
        # Sum over unobserved suffixes. No new order after exit.
        m=weight187(t,n,b,c.fair)*(c.fair ? 2 : 4)^(c.h-t)
        actual=m
        if !isempty(c.belief)
            m=sum(c.belief[1+n+(j<<t)] for j in 0:2^(c.h-t)-1)
        end
        mask=UInt64(0)
        if z>=c.target
            for j in 0:2^(c.h-t)-1
                mask |= UInt64(1)<<(n+(j<<t))
            end
        end
        return (m*(z>=c.target),m*(w>=c.target),m*(w< -40),isempty(c.belief) ? m*cap : actual*(z>=c.target),mask)
    end
    if t==c.reveal && b==0
        return plus187(solve187(c,t,n,p,lo,q,lots,z,w,last,age,trim,cap,1,forced),
                       solve187(c,t,n,p,lo,q,lots,z,w,last,age,trim,cap,-1,forced))
    end
    wait=c.right && q==0 && p-lo<8
    actions=wait ? (0:0) : choices187(c.rule,q,lots,p,last,age,trim)
    best=(-1,0,0,0,UInt64(0))
    unionmask=UInt64(0)
    for a in actions
        c.rule==:noTrim && 0<a<q && continue
        forced>=0 && forced!=a && continue
        reserve=t+1<c.h ? c.k : 0
        safe=safe187(z,q,a,c.k,reserve)
        # Fixed schedules liquidate if their desired position violates reserve.
        if !safe && c.rule in (:time,:price,:both)
            a=0
            safe=true
        end
        y=zero187
        for s in (-1,1)
            v=cash187(z,q,a,s,c.k)
            min(z-4max(a-q,0),v-2reserve*a)< -40 && continue
            stress=cash187(w,q,a,s,1)
            min(w-4max(a-q,0),stress-2*(t+1<c.h)*a)< -40 && (stress=-10000)
            r=p+4s
            child=solve187(c,t+1,n+((s==1)<<t),r,min(lo,r),a,fifo187(lots,q,a,p),
                           v,stress,a>q ? p : last,wait ? 0 : a>q ? 1 : age+1,
                           trim || a<q,cap || (t<3 && a==4),b)
            @assert child[1]>=0
            y=plus187(y,child)
        end
        unionmask |= y[5]
        safe && y[1]>best[1] && (best=y)
    end
    (best[1],best[2],best[3],best[4],unionmask)
end
function rows187(io,detail,state)
    println(io,"fair,H,K,side,release,rule,den,hit,frozen,breach,earlyCap,oracle")
    println(detail,"path,regime,mass,endPrice,first8,L,R")
    println(state,"downs,H,K,rule,den,hit,q0,q2,q4,q6,q8")
    for fair in (false,true), h in (4,6), k in 0:1, right in (false,true),
        release in (9,3), rule in rules187
        release==3 && (fair || h==4 || !(rule in (:free,:once,:gap,:adaptive))) && continue
        c=Tree187(h,k,right,rule,release,fair,24)
        x=solve187(c)
        oracle=sum(weight187(h,n,0,fair) for n in 0:2^h-1 if isodd(x[5]>>n);init=0)
        println(io,join((Int(fair),h,k,right ? "R" : "L",release,rule,den187(h,fair),x[1:4]...,oracle),","))
    end
    for n in 0:63, b in (1,-1)
        path=[isodd(n>>i) ? 4 : -4 for i in 0:5]
        j=findfirst(>=(8),cumsum(path))
        hits=map((false,true)) do right
            # Trace one canonical causal optimizer, never passing suffix to solver.
            p=lo=q=z=last=age=0
            lots=empty187
            trim=false
            c=Tree187(6,1,right,:free,9,false,24)
            for t in 0:5
                q==0 && age>0 && break
                vals=[solve187(c,t,n%(1<<t),p,lo,q,lots,z,z,last,age,trim,false,0,a)[1] for a in 0:4]
                a=argmax(vals)-1
                z=cash187(z,q,a,sign(path[t+1]),1)
                lots=fifo187(lots,q,a,p)
                trim |= a<q
                age=a==q==0 ? 0 : a>q ? 1 : age+1
                a>q && (last=p)
                q=a
                p+=path[t+1]
                lo=min(lo,p)
            end
            Int(z>=24)
        end
        println(detail,join((join(ifelse.(path.>0,"U","D")),b,weight187(6,n,b,false),
                             sum(path),something(j,0),hits...),","))
    end
    for d in 1:3, h in (4,6), k in 0:1, rule in (:free,:once)
        c=Tree187(h,k,false,rule,9,false,24)
        z=-4-8d
        vals=[solve187(c,d,0,-4d,-4d,1,empty187,z,z,0,d,false,false,0,a)[1] for a in 0:4]
        println(state,join((d,h,k,rule,weight187(d,0,0,false)*4^(h-d),maximum(vals),vals...),","))
    end
end
function files187()
    bufs=ntuple(_->IOBuffer(),3)
    rows187(bufs...)
    map(x->String(take!(x)),bufs)
end
if abspath(PROGRAM_FILE)==@__FILE__
    for (i,s) in enumerate(files187())
        write(joinpath(@__DIR__,"../results/E$(186+i).csv"),s)
    end
end
