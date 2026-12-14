# Conditional geometry. A[t,j] is the one-period return in scenario j.
using Statistics
function diameter_bound(A,w,f)
    @assert all(>=(0),w) && sum(w)≈1
    g=sort(abs.(A*(w/sum(w))))
    left=sum(g)-f
    @assert left>=-1e-7
    for (i,x) in enumerate(g)
        if x>left && x>0
            return 2*(i-1+max(0,left)/x)/length(g)
        end
        left-=x
    end
    2.
end
function netedge(A,flo,fhi,sg)
    n,m=size(A)
    model=labmodel()
    @variable(model,-1<=x[1:n]<=1)
    con=@constraint(model,[j=1:m],sum(x[t]*A[t,j] for t=1:n)>=fhi)
    @objective(model,Max,sg*sum(x)/n)
    optimize!(model)
    assert_is_solved_and_feasible(model;dual=true)
    q=clamp.(value.(x),-1.,1.)
    w=max.(dual.(con),0.)
    upper=sum(abs,A*w .+ sg/n)-sum(w)*flo
    lower=sg*mean(q)
    margin=minimum(A'*q)-fhi
    @assert margin>=-1e-7 && -1e-8<=upper-lower<2e-5
    (;q,w,upper,lower,margin,seconds=solve_time(model),status=termination_status(model))
end
function geom_pair(A,h,alpha)
    H=vec(sum(abs,A;dims=1))
    n=size(A,1)
    @assert 0<alpha<1 && 0<h.lower<=h.upper+1e-7
    lo,hi=minmax(h.lower,h.upper)
    f=alpha*hi+2e-7
    @assert f<lo
    a=netedge(A,alpha*lo,f,1)
    b=netedge(A,alpha*lo,f,-1)
    dl=mean(abs.(a.q-b.q))
    du=diameter_bound(A,h.λ,alpha*lo)
    radiusL=(1-alpha)*lo/(lo+maximum(H))
    radiusH=(1-alpha)*hi/(hi+minimum(H))
    @assert dl<=du+1e-7
    @assert minimum((1-radiusL)*(A'*h.q) .- radiusL*H)>=alpha*lo-1e-6
    (;a,b,dl,du,radiusL,radiusH)
end
