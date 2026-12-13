using Statistics
function features(r,q;tol=1e-8)
    n=length(q)
    @assert n>0 && length(r)>=n && iseven(length(r)-n) && tol>=0
    k=(length(r)-n)÷2
    x=r[k+1:k+n]
    s=spectrum(r,q)
    pnl=x.*q
    equity=[0.;cumsum(pnl)]
    scale=sum(abs,x)
    mass=sum(abs,pnl)
    side=map(a->abs(a)<=tol ? 0 : Int(sign(a)),q)
    lengths=Int[]
    gains=Float64[]
    i=1
    while i<=n
        j=i+1
        while j<=n && side[j]==side[i]
            j+=1
        end
        if side[i]!=0
            push!(lengths,j-i)
            push!(gains,sum(view(pnl,i:j-1)))
        end
        i=j
    end
    wins=gains.>tol
    losses=gains.< -tol
    avg(v)=isempty(v) ? missing : mean(v)
    ac=n<3 || all(==(q[1]),q[1:end-1]) || all(==(q[end]),q[2:end]) ? missing : cor(q[1:end-1],q[2:end])
    (;optimal=minimum(s),original=s[k+1],capture=scale==0 ? missing : minimum(s)/scale,
      spectrum=s,directional=mean(q),gross=mean(abs,q),turnover=sum(abs,diff([0.;q;0.])),
      autocorrelation=ac,holding=avg(lengths),flat=mean(side.==0),
      concentration=mass==0 ? missing : sum(abs2,pnl./mass),
      drawdown=maximum(accumulate(max,equity).-equity),winrate=avg(wins),
      payoff=any(wins)&&any(losses) ? -mean(gains[wins])/mean(gains[losses]) : missing,
      winning_duration=avg(lengths[wins]),losing_duration=avg(lengths[losses]),
      lengths,gains)
end
