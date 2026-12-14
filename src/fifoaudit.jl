# Integer quantities and increments. Caller must ensure intermediate sums fit.
function fifoqueue(r,q)
    @assert length(r)==length(q)
    lots=Tuple{Int,eltype(r)}[]
    bad=Int[]
    p=zero(eltype(r))
    prev=0
    for t in eachindex(q)
        a=q[t]
        if sign(a)!=sign(prev)
            empty!(lots)
            prev=0
        end
        m=abs(a)-abs(prev)
        if m>0
            profit=zero(p)
            for (qty,entry) in lots
                profit+=qty*sign(a)*(p-entry)
            end
            profit<0 && push!(bad,t)
            push!(lots,(m,p))
        end
        while m<0
            b,z=popfirst!(lots)
            b+m>0 && pushfirst!(lots,(b+m,z))
            m+=b
        end
        p+=r[t]
        prev=a
    end
    bad
end
function fifosuffix(r,q)
    # A-B formula summed backwards: latest buys fill outstanding inventory first.
    bad=Int[]
    for t=2:length(q)
        y=q[t-1]
        y!=0 && sign(y)==sign(q[t]) && abs(q[t])>abs(y) || continue
        left=abs(y)
        g=h=zero(eltype(r))
        for j=t-1:-1:1
            g+=sign(y)*r[j]
            prior=j>1 && sign(q[j-1])==sign(y) ? abs(q[j-1]) : 0
            add=min(left,max(0,abs(q[j])-prior))
            h+=add*g
            left-=add
            left==0 && break
        end
        @assert left==0
        h<0 && push!(bad,t)
    end
    bad
end
const priceunit67=Int128(1)<<80
const grid67=1<<26
function exact67(x,q,J,H)
    @assert length(q)<=4096 && length(x)==length(q)+2 && maximum(abs,q)<=grid67
    @assert maximum(abs,x)<16
    r=Int128.(x.*priceunit67)
    R=r[2:end-1]
    bad=fifoqueue(R,q)
    @assert bad==fifosuffix(R,q)
    den=grid67*priceunit67
    d=Int128(0)
    v=typemax(Int128)
    for j=-1:1
        e=p=Int128(0)
        for t in eachindex(q)
            e+=r[t+j+1]*q[t]
            p=max(p,e)
            j in J && (d=max(d,p-e))
        end
        v=min(v,e)
    end
    (;bad,v,d,ok=d<=Int128(H*den),den)
end
