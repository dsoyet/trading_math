# Blockwise observation errors. Requires solve.jl and cost.jl.
function blockfloor(x,q,k,b)
    @assert length(x)==length(q)+2k && b>0 && k>=0
    sum(minimum(sum(q[t]*x[t+j] for t=l:min(l+b-1,length(q))) for j=0:2k)
        for l=1:b:length(q))
end
function blocklp(x,k,b,c)
    n=length(x)-2k
    @assert n>=1 && b>=1 && k>=0 && c>=0
    B=cld(n,b)
    m=2k+1
    model=labmodel()
    @variable(model,-1<=q[1:n]<=1)
    @variable(model,z[1:B])
    rows=@constraint(model,[i=1:B,j=1:m],
        sum(x[t+j-1]*q[t] for t=(i-1)*b+1:min(i*b,n))>=z[i])
    cost=0.
    if c>0
        cost=c*sum(tvvars(model,q))
    end
    @objective(model,Max,sum(z)-cost)
    optimize!(model)
    assert_is_solved_and_feasible(model;dual=true)
    y=clamp.(value.(q),-1.,1.)
    p=dual.(rows)
    err=max(maximum(abs,sum(p;dims=2).-1),-minimum(p),maximum(abs,value.(q).-y))
    w=max.(0.,p)
    w./=sum(w;dims=2)
    g=[dot(view(w,cld(t,b),:),view(x,t:t+2k)) for t=1:n]
    lo=blockfloor(x,y,k,b)-c*turn(y)
    hi=pathdp(g,c).v
    gap=max(abs(hi-lo),abs(objective_value(model)-lo))
    @assert err<1e-7 && gap<=1e-6
    (;q=y,w,lo,hi,gap,err,status=termination_status(model),sec=solve_time(model))
end

# Enumerate all ternary words inside a block. Each endpoint stores only its
# best prefix. Crossing the seam pays |new-old|, including a doubled reversal.
function blockgrid(x,k,b,c)
    n=length(x)-2k
    @assert n>0 && 1<=b<=10 && k>=0 && c>=0
    prev=[-Inf,0.,-Inf]
    next=similar(prev)
    B=cld(n,b)
    trace=Array{Int}(undef,B,3,2)
    q=zeros(Int8,n)
    tmp=zeros(Int8,b)
    values=zeros(2k+1)
    for i=1:B
        start=1+(i-1)*b
        len=min(b,n-start+1)
        fill!(next,-Inf)
        for code=0:3^len-1
            fill!(values,0.)
            inner=0
            a=code
            for t=1:len
                a,j=divrem(a,3)
                tmp[t]=j-1
                t>1 && (inner+=abs(tmp[t]-tmp[t-1]))
                for s=1:2k+1
                    values[s]+=tmp[t]*x[start+t+s-2]
                end
            end
            score=minimum(values)-c*inner
            u=tmp[1]+2
            v=tmp[len]+2
            for j=1:3
                z=prev[j]+score-c*abs(u-j)
                if z>next[v]
                    next[v]=z
                    trace[i,v,1]=code
                    trace[i,v,2]=j
                end
            end
        end
        prev,next=next,prev
    end
    value,last=findmax(prev.-[c,0.,c])
    for i=B:-1:1
        start=1+(i-1)*b
        a,last=trace[i,last,1],trace[i,last,2]
        for t=start:min(start+b-1,n)
            a,j=divrem(a,3)
            q[t]=j-1
        end
    end
    err=abs(blockfloor(x,q,k,b)-c*turn(q)-value)
    @assert err<1e-7
    (;value,q,err)
end
