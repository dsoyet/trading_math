include("phase3.jl")
include("read3.jl")
function brute102(l,P)
    q=length(l)
    total=big(0)
    for mask=0:(1<<q)-1
        state=[1+((mask>>(i-1))&1) for i=1:q]
        weight=prod(P[state[i],state[mod1(i+1,q)]] for i=1:q)
        d=sum(l[i] for i=1:q if state[i]==2;init=0)
        total+=weight*big(25)^(2*(sum(l)-d))*big(27)^(2d)
    end
    total
end
function case102(rho5,q,d)
    P=[15+rho5 5-rho5;15-3rho5 5+3rho5]
    @assert all(>(0),P) && all(==(20),sum(P;dims=2))
    M=[Diagonal([big(25)^(2i),big(27)^(2i)])*P for i=1:3+d]
    l=zeros(Int,q)
    S=3q+d
    best=big(-1)
    balanced=minimums=both=total=0
    function step(i,left,A)
        if i<=q
            for k=(i==q ? left : 0):left
                l[i]=3+k
                step(i+1,left-k,A*M[3+k])
            end
            return
        end
        a=tr(A)
        if q<=5
            @assert a==brute102(l,P)
        end
        b=true
        for start=1:q
            u=0
            for k=1:q-1
                u+=l[mod1(start+k-1,q)]
                if abs(q*u-k*S)>=q
                    b=false
                    break
                end
            end
            b || break
        end
        total+=1
        balanced+=b
        if best<0 || a<best
            minimums=both=0
            best=a
        end
        if a==best
            minimums+=1
            both+=b
        end
    end
    step(1,d,Matrix{BigInt}(I,2,2))
    @assert total==binomial(d+q-1,q-1) && balanced==q÷gcd(q,S)
    if rho5>0
        @assert both==balanced==minimums
    elseif rho5==0
        @assert both==balanced && minimums==binomial(q,S%q)
    end
    (;rho5,q,d,S,total,balanced,minimums,both,best,status="EXACT")
end
function run102()
    rows=[case102(r,q,d) for r in (1,4,0,-1) for q=2:9 for d=0:10]
    for r in (1,4,0,-1)
        a=filter(x->x.rho5==r,rows)
        println((r,sum(x.total for x in a),count(x->x.both==0,a),count(x->x.both==x.minimums,a)))
    end
    write3("E102.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && now()<limit3 && run102()
