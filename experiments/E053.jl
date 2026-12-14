include("phase3.jl")
const N53=262144
function run53(g)
    @assert 1<=g<=8
    path=joinpath(phase3,"E053-$g.csv")
    for i=g:8:64
        seed=3110000+i
        z=randn(Xoshiro(seed),N53+8)
        for rho in (0.,.9,.99,.999)
            x=copy(z)
            for t=2:length(x)
                x[t]=rho*x[t-1]+sqrt(1-rho^2)*x[t]
            end
            sha=hash3(x)
            for k in (1,2,4)
                y=(x[5-k:end-4-k].+x[5+k:end-4+k])./2
                for a in (0.,.125,.5,1.,2.)
                    now()<limit3 || return
                    seen3(path,"$i,$rho,$k,$a") && continue
                    c=a*sqrt(1-rho)
                    q=zeros(N53)
                    elapsed=@elapsed begin
                        state=0.
                        upper=0.
                        for t=1:N53
                            u=state+y[t]
                            q[t]=u
                            state=clamp(u,-c,c)
                            upper+=abs(u-state)
                        end
                        upper+=abs(state)
                        # Final binary sign maximizes total, binary terminal cost is c.
                        upper-=2c
                        q[end]=sign(q[end])
                        for t=N53-1:-1:1
                            q[t]=sign(q[t]+c*q[t+1])
                        end
                    end
                    @assert all(v->abs(v)==1,q)
                    cols=[dot(q,@view x[5+j:end-4+j]) for j=-k:k]
                    tv=sum(abs,diff(q))+2
                    lo=dot(q,y)-c*tv
                    @assert abs(lo-upper)<=1e-6 (k,c,lo,upper)
                    checkpoint3(path,(;i,rho,k,a,c,seed,sha,qsha=hash3(q),tv,lo,upper,elapsed,status="DP",cols=join(cols,':')))
                end
            end
        end
    end
end
run53(parse(Int,only(ARGS)))
