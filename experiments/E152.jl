include("phase3.jl")
include("read3.jl")
function case152(n,m,b)
    function tree(t,e,peak,k,mask)
        peak-e>=b && return 8^(n-t)
        t==n && return 0
        best=0
        for a=0:min(k,1)
            mask>=0 && (mask>>t)&1!=a && continue
            p=1+2a
            best=max(best,p*tree(t+1,e-1,peak,k-a,mask)+(8-p)*tree(t+1,e+1,max(e+1,peak),k-a,mask))
        end
        best
    end
    function val(mask)
        d=zeros(Int,b+1)
        d[1]=1
        for j=0:n-1
            p=1+2*((mask>>j)&1)
            y=zeros(Int,b+1)
            y[end]=8d[end]
            for i=1:b
                y[max(1,i-1)]+=(8-p)*d[i]
                y[i+1]+=p*d[i]
            end
            d=y
        end
        n<=7 && @assert d[end]==tree(0,0,0,m,mask)
        d[end]
    end
    front=(1<<m)-1
    back=front<<(n-m)
    fixed=best=block=0
    for mask=front:back
        count_ones(mask)==m || continue
        z=val(mask)
        if z>fixed
            best=mask
            fixed=z
        end
        mask>>trailing_zeros(mask)==front && (block=max(block,z))
    end
    v=zeros(Int,b+1,m+1)
    v[end,:].=1
    for t=1:n
        x=zeros(Int,b+1,m+1)
        x[end,:].=8^t
        for i=1:b,k=0:m,a=0:min(k,1)
            p=1+2a
            x[i,k+1]=max(x[i,k+1],p*v[i+1,k+1-a]+(8-p)*v[max(i-1,1),k+1-a])
        end
        v=x
    end
    adapt=v[1,end]
    n<=7 && @assert adapt==tree(0,0,0,m,-1)
    @assert adapt>=fixed>=block
    (;n,m,b,den=8^n,first=val(front),last=val(back),block,fixed,best,adapt,status="EXACT")
end
function run152()
    a=[case152(n,m,b) for n=4:14 for m=1:4 for b=2:min(n,6)]
    write3("E152.csv",a)
    println((length(a),count(t->t.block<t.fixed,a),count(t->t.fixed<t.adapt,a)))
    println(argmax(t->t.adapt/t.fixed,a))
    println(argmax(t->t.fixed/t.block,a))
end
abspath(PROGRAM_FILE)==(@__FILE__) && run152()
