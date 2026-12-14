include("phase3.jl")
include("../src/solve.jl")
include("../src/features.jl")
include("../src/cost.jl")
include("../src/blockclock.jl")
function main47(g)
    @assert 1<=g<=4
    mkpath(phase3)
    p=joinpath(phase3,"E047-$g.csv")
    for i=g:4:24
        seed=2510000+i
        x=randn(Xoshiro(seed),770)
        for c in (0.,.125),b in (1,2,4,8,16,64,768)
            now()<limit3 || return
            seen3(p,join((i,c,b),',')) && continue
            z=blocklp(x,1,b,c)
            q=z.q
            f=features(x,q)
            s=[abs(y)<=1e-8 ? 0 : sign(y) for y in q]
            idx=[t for t=1:768 if s[t]!=0 && (t==1 || s[t]!=s[t-1])]
            @assert length(idx)==length(f.lengths)
            run=b<=8 ? (@timed blockgrid(x,1,b,c)) : nothing
            gq=Int8[]
            gv=gt=ge=missing
            if !isnothing(run)
                gv,gt,ge,gq=run.value.value,run.time,run.value.err,run.value.q
                @assert gv<=z.hi+1e-7 && (b!=1 || abs(gv-z.lo)<1e-7)
            end
            if c==0 && b==1
                @assert all(>(0),f.gains)
                @assert all(t->s[t]==sign(x[t]),idx)
            end
            file="E047-$(i)_$(c)_$b.bin"
            atomic(io->write(io,q,z.w,gq),joinpath(phase3,file))
            checkpoint3(p,(;i,c,b,seed,hash=hash3(x),K=1,n=768,status=z.status,lo=z.lo,hi=z.hi,
                gap=z.gap,err=z.err,sec=z.sec,grid=gv,gsec=gt,gerr=ge,
                active=1-f.flat,trades=length(idx),duration=f.holding,tv=f.turnover,
                aligned=mean(t->s[t]==sign(x[t]),idx),win=f.winrate,
                winT=f.winning_duration,lossT=f.losing_duration,file))
        end
    end
end
main47(parse(Int,only(ARGS)))
