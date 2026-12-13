# D009. The generator is part of the definition; store hash of unscaled path.
function d009(g,i)
    rho=(-.8,-.4,0.,.4,.8)[g]
    seed=920000+100g+i
    rng=Xoshiro(seed)
    r=randn(rng,272)
    for t=2:length(r)
        r[t]=rho*r[t-1]+sqrt(1-rho^2)*r[t]
    end
    hash=bytes2hex(sha256(reinterpret(UInt8,r)))
    scale=mean(abs,r[11:262])
    (;id="D009-$g-"*lpad(i,2,'0'),seed,rho,r=r./scale,scale,hash)
end
function savepoint(path,lines)
    atomic(io->foreach(s->println(io,s),lines),path)
end
