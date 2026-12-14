include("phase3.jl")
include("read3.jl")
function validate47(r)
    x=randn(Xoshiro(r.seed),770)
    @assert hash3(x)==r.hash && r.status=="OPTIMAL"
    B=div(r.n,r.b)
    function replay(q)
        y=reshape(q,:,B)
        vals=[vec(sum(y.*reshape(x[j:j+r.n-1],:,B);dims=1)) for j=1:3]
        sum(min.(vals...))-r.c*sum(abs,diff([0.;q;0.]))
    end
    open(joinpath(phase3,r.file)) do io
        q=read!(io,zeros(r.n))
        w=read!(io,zeros(B,3))
        @assert maximum(abs,q)<=1 && minimum(w)>=0 && maximum(abs,sum(w;dims=2).-1)<1e-12
        @assert abs(replay(q)-r.lo)<1e-7
        # Independent long-only and short-only DPs. Subtract positions:
        # opposing exposure cancels at no greater TV. Splitting a signed q
        # into positive and negative parts preserves TV, giving equality.
        function one_side(d)
            flat,live=0.,-Inf
            for t=1:r.n
                g=sum(x[t+j-1]*w[cld(t,r.b),j] for j=1:3)
                flat,live=max(flat,live-r.c),max(flat-r.c,live)+d*g
            end
            max(flat,live-r.c)
        end
        @assert abs(r.hi-one_side(1)-one_side(-1))<1e-7
        if !ismissing(r.grid)
            a=read!(io,zeros(Int8,r.n))
            @assert maximum(abs,a)<=1 && abs(replay(a)-r.grid)<1e-7
        end
        @assert eof(io)
    end
end
function main47()
    rows=vcat([rows3("E047-$g.csv") for g=1:4]...)
    @assert length(rows)==length(Set((r.i,r.c,r.b) for r in rows))==336
    foreach(validate47,rows)
    data=map(groups3(r->(r.i<=12 ? 1 : 2,r.c,r.b),rows)) do ((batch,c,b),rs)
        @assert length(rs)==12
        (;batch,c,b,value=mean(r.lo/r.n for r in rs),
          gridLoss=b<=8 ? mean(1-r.grid/r.lo for r in rs) : missing,
          active=mean(r.active for r in rs),duration=mean(r.duration for r in rs),
          turnover=mean(r.tv/r.n for r in rs),entry=mean(r.aligned for r in rs),
          wins=mean(r.win for r in rs),lossDefined=count(r->!ismissing(r.lossT),rs),
          gap=maximum(r.gap for r in rs))
    end
    write3("summary047.csv",data)
    println(maximum(r.gap for r in rows)," ",maximum(r.err for r in rows))
end
main47()
