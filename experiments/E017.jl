include("tables.jl")
include("../src/features.jl")
include("../src/solve.jl")
using Dates
function main()
    file=joinpath(phase,"E017.csv")
    rows=isfile(file) ? readlines(file) : ["id,K,N,W,L,winT,lossT,top,top80,cut,entrytrend,holdtrend,mintrade"]
    for d=1:6,i=1:100
        now()<DateTime(2026,12,14,4) || return
        id="D00$d-"*lpad(i,3,'0')
        any(startswith("$id,"),rows) && continue
        v=window(sample(id),10000,20)
        n=length(v)-40
        for k in (0,1,3,10,20)
            q=open(io->read!(io,zeros(n)),joinpath(phase,"E005","$id-$k.bin"))
            f=features(v[21-k:end-20+k],q)
            win=sort(filter(>(1e-8),f.gains);rev=true)
            W=length(win)
            L=count(<(-1e-8),f.gains)
            top=W>=5 ? sum(win[1:cld(W,5)])/sum(win) : missing
            cut=W>0 && L>0 ? Int(f.winning_duration>f.losing_duration) : missing
            s=[abs(z)<=1e-8 ? 0 : sign(z) for z in q]
            openidx=[j for j=1:n if s[j]!=0 && (j==1 || s[j-1]!=s[j])]
            @assert length(openidx)==length(f.gains)
            aligned=s.*v[20:end-21].>0
            enter=isempty(openidx) ? missing : mean(aligned[openidx])
            hold=isempty(openidx) ? missing : sum(aligned)/count(!iszero,s)
            push!(rows,join((id,k,length(f.gains),W,L,f.winning_duration,f.losing_duration,top,
                ismissing(top) ? missing : Int(top>=.8),cut,enter,hold,minimum(f.gains;init=Inf)),','))
        end
        atomic(io->foreach(s->println(io,s),rows),file)
    end
end
main()
