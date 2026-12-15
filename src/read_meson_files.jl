using Statistics, ADerrors

@doc raw"""
     read_GlobalHeader(path::String)::GlobalHeader

safely read a global header from a meson.dat.
See also [`GlobalHeader`](@ref)
"""
function read_GlobalHeader(path::String)::GlobalHeader
    data =   open(path, "r")
    gh =  zeros(Int32, 4)
    read!(data, gh)
    close(data)
    return GlobalHeader(gh)
end

@doc raw"""
     __read_GlobalHeader(file)::GlobalHeader

read a global header from an already open meson.dat.
It assumes `file` is in the correct state
See also [`GlobalHeader`](@ref)
"""
function __read_GlobalHeader(file)::GlobalHeader
    gh = zeros(Int32,4)
    read!(file, gh)
    return GlobalHeader(gh)
end

@doc raw"""
     __read_Qsmearing(file)

Return a `Smearing{QuarkSmearing.Type}` with the information stored in `file`. `file` is assumed to be in the correct state
See also [`QuarkSmearing`](@ref)
"""
function __read_Qsmearing(file)::Smearing{QuarkSmearing.Type}
    qs = read(file,Int32) |> QuarkSmearing.Type
    qs == QuarkSmearing.Local && (return Smearing(qs))
    n = read(file,Int32)
    eps = read(file,Float64)
    return Smearing(qs,n,eps)
end

@doc raw"""
     __read_Gsmearing(file,qs::Smearing{QuarkSmearing.Type})

Return a `Smearing{GluonicSmearing.Type}` with the information stored in `file`. `file` is assumed to be in the correct state.
For some type of Smearing, the informations are taken from `qs`
See also [`GluonicSmeaing`](@ref) [`QuarkSmearing`](@ref)
"""
function __read_Gsmearing(file,qs::Smearing{QuarkSmearing.Type})::Smearing{GluonicSmearing.Type}
    gs = read(file,Int32) |> GluonicSmearing.Type
    gs == GluonicSmearing.Local && (return Smearing(gs))
    if (gs == GluonicSmearing.Quark3DGradientFlow ||
        gs == GluonicSmearing.QuarkGradientFlow)
        return Smearing(gs,qs.niter,qs.eps)
    end
    n = read(file,Int32)
    eps = read(file,Float64)
    return Smearing(gs,n,eps)
end

@doc raw"""
     __read_corrHeader!(ch::AbstractVector{CorrHeader},file)

update `ch` with `CorrHeader` object. It assume `file` is already open and in the correct state.
See also [`CorrHeader`](@ref)
"""
function __read_CorrHeader!(ch::AbstractVector{CorrHeader},file)::Nothing
    aux_f = zeros(Float64, 6)
    aux_i = zeros(Int32, 4)
    theta = zeros(Float64, 6)
    @inbounds for k in eachindex(ch)
        read!(file, aux_f)
        read!(file, theta)
        qs1 = __read_Qsmearing(file)
        qs2 = __read_Qsmearing(file)
        gs1 = __read_Gsmearing(file,qs1)
        gs2 = __read_Gsmearing(file,qs2)
        read!(file, aux_i)
        ch[k] =  CorrHeader(aux_f, aux_i, theta, [qs1, qs2, gs1, gs2])
    end
end

@doc raw"""
     read_CorrHeader(path::String)::Vector{CorrHeader}

Safely read the correlators header in `path`, a meson.dat file.
See also [`CorrHeader`](@ref)
"""
function read_CorrHeader(path::String)::Vector{CorrHeader}
    data = open(path, "r")
    gh = __read_GlobalHeader(data)
    a = Vector{CorrHeader}(undef, gh.ncorr)
    __read_CorrHeader!(a,data)
    close(data)
    return a
end

@doc raw"""
     __find_match(ch::AbstractArray{CorrHeader},gsrc::Gamma,gsnk::Gamma)       (1)
     __find_match(ch::AbstractArray{CorrHeader},gamma::NTuple{2,Gamma}...) (2)

given an array of `CorrHeader`, return the indices `I` such that `ch[I]` contains the correlator with the gamma structure specified
In (1), `gsrc` or `gsnk` can be `None`, and will match any gama structure. In (2), each NTuple contain `2` gamma structure, that cannot be `None`.

(1) should be preferred when interested in one gamma structure at `sink` and/or  `src`.
(2) shoudl be preferred when different gamma structure `(gsrc,gsnk)` are needed.

See also [`CorrHeader`](@ref), [`Gamma`](@ref)

## Example

julia```
   ch = read_CorrHeader(path)
   I1 = __find_match(ch,G5,G5) ## all the G5-G5 correlators
   I2a = __find_match(ch,G5,None) ## all the G5-Γ correlators
   I2b = __find_match(ch,None,G5) ## all the Γ-G5 correlators
   I3 = __find_match(ch,(G5,G5)) ## equal to I1, but slower
   I4 = __find_match(ch,(G1,G1),(G2,G2),(G3,G3)) ## all the Gi-Gi correlators.
```
"""
function __find_match(ch::AbstractArray{CorrHeader},g1::Gamma,g2::Gamma)
    function f(x)
        return (x.type[1] == g1 || g1 ==None) &&  (x.type[2] == g2 || g2==None)
    end
    findall(f,ch)
end

function __find_match(ch::AbstractArray{CorrHeader},gamma::NTuple{2,Gamma}...)
    function f(x)
        return x.type in gamma
    end
    findall(f,ch)
end

@doc raw"""
     __read_mesons(path,gh::GlobalHeader,ch::AbstractVector{CorrHeader},match::AbstractVector{Int64}; id, nnoise_trunc = nothing, correction = false, nconf = 0, check_all = false)::Vector{CorrData}

Reads a meson.dat file, given `gh`, `ch` and a vector of indices such that `ch[match]` are the requested correlators.
The keyword parameter `id` is expected.

If `correction` is `true` then the meson file is expected to contain correction data for a Truncated Solver Method:
the first half of the correlators in the file are the exact ones and the second half the corresponding sloppy ones.
The routine returns, for each requested pair, the difference exact - sloppy, labelled with the header of the exact correlator.
The correction is meant to be combined later with the sloppy data read with `correction = false`.

`nconf` is the number of configurations to keep (`0` keeps all of them).

`check_all` toggles a verbose check of all the read input.
"""
function __read_mesons(path,gh,ch,match;
                       nnoise_trunc=nothing,
                       id::String,
                       correction::Bool = false,
                       nconf::Int64 = 0,
                       check_all::Bool = false)
    ncorr = gh.ncorr
    tvals = gh.tvals
    nnoise = gh.nnoise
    nnoise_trunc = isnothing(nnoise_trunc) ? nnoise : min(nnoise, nnoise_trunc)
    ncfg = let
        fsize = filesize(path)
        datsize =  4 + sum(c.dsize for c in ch) * tvals * nnoise
        div(fsize - gh.hsize - sum(c.hsize for c in ch), datsize)
    end
    nconf = nconf == 0 ? ncfg : min(nconf,ncfg)
    if correction
        half = div(ncorr,2)
        nfirst = count(<=(half), match)
        (iseven(ncorr) && 2*nfirst == length(match)) ||
            error("[read_mesons] correction=true needs an even number of correlators in the file and the same number of requested correlators in each half of it. Found ncorr=$(ncorr), $(nfirst) requested in the first half and $(length(match)-nfirst) in the second half")
    end
    N = correction ? div(length(match),2) : length(match)
    data_re = zeros(N, ncfg, tvals)
    data_im = zeros(N, ncfg, tvals)
    vcfg  = Array{Int32}(undef, ncfg)
    tmp   = Array{Float64}(undef, 2*tvals*nnoise)
    tmp_v = view(tmp,1:tvals*nnoise)
    open(path,"r") do data
        seek(data, gh.hsize + sum(c.hsize for c in ch))
        @inbounds for icfg = 1:ncfg
            vcfg[icfg] = read(data, Int32)
            c,sgn=1,+1
            @inbounds for k = 1:ncorr
                ## if correction, the second half of the file holds the sloppy correlators: they are subtracted from the exact ones
                if correction && k == div(ncorr,2)+1
                    c,sgn = 1,-1
                end
                if !(k in match)
                    seek(data, position(data)  + ch[k].dsize*tvals*nnoise)
                    continue
                end
                if ch[k].is_real
                    read!(data, tmp_v)
                    tmp2 = reshape(tmp_v, (nnoise, tvals))
                    tmp2 = mean(tmp2[1:nnoise_trunc, :], dims=1)
                    data_re[c, icfg, :] .+= sgn * tmp2[1, :]
                else
                    read!(data, tmp)
                    tmp2 = reshape(tmp, (2, nnoise, tvals))
                    tmp2 = mean(tmp2[:, 1:nnoise_trunc, :], dims=2)
                    data_re[c, icfg, :] .+= sgn*tmp2[1, 1, :]
                    data_im[c, icfg, :] .+= sgn*tmp2[2, 1, :]
                end
                c+=1
            end
        end
    end
    res = Array{CorrData}(undef, N)
    @inbounds for c in 1:N
        cm = match[c]
        res[c] = CorrData(ch[cm],vcfg,data_re[c, 1:nconf, :],
                          data_im[c, 1:nconf, :],id)
    end
    return res
end

function get_id(path,id)
    !isnothing(id) && return id
    bname = basename(path)
    m = findfirst(r"[A-Z][0-9]{3}r[0-9]{3}", bname)
    return bname[m[1:4]]
end

@doc raw"""
     read_mesons(path::String,gsrc::Gamma=None,gsnk::Gamma=None; id=nothing, nnoise_trunc = nothing,correction::Bool=false, nconf::Int64=0, check_all::Bool=false)::Vector{CorrData}
     read_mesons(path::String,gamma::NTuple{2,Gamma}...; id=nothing, nnoise_trunc = nothing,correction::Bool=false,nconf::Int64=0, check_all::Bool=false)::Vector{CorrData}
     read_mesons(path::AbstractVector{String}, p...;nconf::Vector{Int64} = zeros(Int64, length(path)),k... )::Vector{Vector{CorrData}}

It reads the correlators saved in a meson.dat file. It returns a `Vector{CorrData}`. The gamma structures at source and/or sink are selected either by specifying
`gsrc` and `gsnk` or by giving a list of `Tuple` as `(gsrc,gsnk)` couple.
`nnoise_trunc` expect and `Integer` number that indicate the number of noise sources that are requested. `nconf` indicate the number of configurations to keep. If zero or larger then the actual number of configurations, keeps all the configurations otherwise keeps `nconf` configurations.
If `correction` is `true`, the file is read as a Truncated Solver Method correction file and the difference exact - sloppy is returned (see [`__read_mesons`](@ref)).
`check_all` toggles a verbose check of all the read input.
"""
function read_mesons(path::String,
                     gsrc::Gamma = None,
                     gsnk::Gamma = None;
                     id = nothing,
                     nnoise_trunc = nothing,
                     correction::Bool=false,
                     nconf::Int64 = 0,
                     check_all::Bool = false)::Vector{CorrData}
    id = get_id(path,id)
    gh = read_GlobalHeader(path)
    c_header = read_CorrHeader(path)
    corr_match = __find_match(c_header,gsrc,gsnk)
    return  __read_mesons(path,gh,c_header,corr_match,
                          nnoise_trunc = nnoise_trunc,
                          id=id,correction=correction,
                          nconf=nconf, check_all=check_all)
end

function read_mesons(path::String,
                     gamma::NTuple{2,Gamma}...;
                     id = nothing,
                     nnoise_trunc = nothing,
                     correction::Bool=false,
                     nconf::Int64 = 0,
                     check_all::Bool = false)::Vector{CorrData}
    id = get_id(path,id)
    g_header = read_GlobalHeader(path)
    c_header = read_CorrHeader(path)
    corr_match = __find_match(c_header,gamma...)
    return __read_mesons(path,g_header,c_header,corr_match,
                         nnoise_trunc = nnoise_trunc,
                         id=id,correction=correction,
                         nconf = nconf, check_all=check_all)
end

function read_mesons(path::AbstractVector{String}, p...;
                     nconf::Vector{Int64} = zeros(Int64,length(path)),
                     k... )::Vector{Vector{CorrData}}
    res = [read_mesons(_path,p...;nconf = nconf[idx],k...)
           for (idx,_path) in enumerate(path)]
    nrep = length(res)
    ncorr = length(res[1])
    cdata = Vector{Vector{CorrData}}(undef, ncorr)
    for icorr = 1:ncorr
        cdata[icorr] = Vector{CorrData}(undef, nrep)
        for r = 1:nrep
            cdata[icorr][r] = res[r][icorr]
        end
    end
    return cdata
end

@doc raw"""
     read_mesons_by_chunk(path::Vector{String},gamma...; nconf::Int64 = 0, id=nothing, nnoise_trunc=nothing, correction::Bool=false, check_all::Bool=false)::Vector{CorrData}
     read_mesons_by_chunk(path::Vector{Vector{String}},gamma...; nconf::Vector{Int64} = zeros(Int64,length(path)), k...)::Vector{Vector{CorrData}}

It reads the meson files in `path` and combines them. It accepts the same parameters as [`read_mesons`](@ref).
If no gamma structure is given, all the correlators are read, as with `gamma = (None, None)`.
`nconf` is passed down to the reading of every chunk: each chunk keeps at most `nconf` configurations (`0` keeps all of them).
The headers are taken from the first chunk. If `check_all` is `true`, the global and correlator headers of every chunk are checked against the ones of the first chunk.
"""
function read_mesons_by_chunk(path::Vector{String},gamma...;
                              nconf::Int64 = 0,
                              id=nothing, nnoise_trunc=nothing,
                              correction::Bool = false,
                              check_all::Bool = false)#::Vector{CorrData}
    gamma = isempty(gamma) ? (None,None) : gamma
    id = get_id(path[1],id)
    gh = read_GlobalHeader(path[1])
    ch = read_CorrHeader(path[1])
    if check_all
        for p in path[2:end]
            read_GlobalHeader(p) == gh ||
                error("[read_mesons_by_chunk] global header of $(p) differs from the one of $(path[1])")
            read_CorrHeader(p) == ch ||
                error("[read_mesons_by_chunk] correlator headers of $(p) differ from the ones of $(path[1])")
        end
    end
    match = __find_match(ch,gamma...)
    N = correction ? div(length(match),2) : length(match)
    res = [CorrData(ch[match[i]],gh.tvals,id) for i in 1:N]
    for p in path
        _r = __read_mesons(p,gh,ch,match,id=id,
                           nnoise_trunc=nnoise_trunc, correction=correction,
                           nconf=nconf, check_all=check_all)
        concat_data!.(res,_r)
    end
    return res
end

function read_mesons_by_chunk(path::Vector{Vector{String}},gamma...;
                              nconf::Vector{Int64} = zeros(Int64,length(path)), k...)
    res = [read_mesons_by_chunk(p,gamma..., nconf=n; k...)
           for (p,n) in zip(path,nconf)]
    nrep = length(res)
    ncorr = length(res[1])
    cdata = Vector{Vector{CorrData}}(undef, ncorr)
    for icorr = 1:ncorr
        cdata[icorr] = Vector{CorrData}(undef, nrep)
        for r = 1:nrep
            cdata[icorr][r] = res[r][icorr]
        end
    end
    return cdata
end

function apply_rw(data::AbstractArray{Float64}, W::AbstractMatrix{Float64}, vcfg = nothing; id = nothing, fs = false)
    nc = size(W,2)
    if isnothing(vcfg)
        vcfg = collect(1:nc)
    end
    if fs == false
        if id == "A653"
            rw1 = W[1, 1:nc]
            rw = rw1
            data_r = data .* rw[vcfg]
            return (data_r, rw)
        else
            rw1 = W[1, 1:nc]
            rw2 = W[2, 1:nc]
            rw = rw1 .* rw2
            data_r = data .* rw[vcfg]
            return (data_r, rw)
        end
    else
        rw1 = W[1, 1:nc]
        rw2 = W[2, 1:nc]
        rw_s = [1.0 for i in 1:nc]
        if id in ["H105r001", "H105r002", "H105r005", "J303", "J303r003"]
            rw_s[flag_s[id]] .= -1.0
        end
        rw = rw1 .* rw2 .* rw_s
        data_r = data .* rw[vcfg]
        return (data_r, rw)
    end
end

function apply_rw(data::AbstractVector{<:AbstractArray{Float64}},
                  W::AbstractVector{<:AbstractMatrix{Float64}}, vcfg = nothing; id = nothing, fs = false)
    nc = size.(W, 2)
    if isnothing(vcfg)
        vcfg = [collect(1:nc[k]) for k=1:length(nc)]
    end
    if fs == false
        if id == "A653"
            rw1 = [W[k][1, 1:nc[k]] for k=1:length(W)]
            rw = [rw1[k] for k =1:length(W)]
            data_r = [data[k] .* rw[k][vcfg[k]] for k=1:length(data)]
            return (data_r, rw)
        else
            rw1 = [W[k][1, 1:nc[k]] for k=1:length(W)]
            rw2 = [W[k][2, 1:nc[k]] for k=1:length(W)]
            rw = [rw1[k] .* rw2[k] for k =1:length(W)]
            data_r = [data[k] .* rw[k][vcfg[k]] for k=1:length(data)]
            return (data_r, rw)
        end
    else
        rw1 = [W[k][1, 1:nc[k]] for k=1:length(W)]
        rw2 = [W[k][2, 1:nc[k]] for k=1:length(W)]
        rw_s = [[1.0 for i in 1:nc[k]] for k=1:length(W)]
        if id == "H105"
            rw_s[1][flag_s["H105r001"]] .= -1.0
            rw_s[2][flag_s["H105r002"]] .= -1.0
        elseif id == "H105r005"
            rw_s[1][flag_s["H105r005"]] .= -1.0
        elseif id == "J303" || id == "J303r003"
            rw_s[1][flag_s["J303r003"]] .= -1.0
        end
        rw = [rw1[k] .* rw2[k] .* rw_s[k] for k =1:length(W)]
        data_r = [data[k] .* rw[k][vcfg[k]] for k=1:length(data)]
        return (data_r, rw)
    end
end

function _check_compatability(cdata::CorrData, corr::Corr)
    header = cdata.header
    src(corr) == header.x0 || return false
    all(gamma_struct(corr)[[1,2]].==header.type)  || return false
    all(kappa(corr)[[1,end]].== header.k)     || return false
    all(mu(corr)[[1,end]] .==header.mu)       || return false
    all(theta(corr)[1].==header.theta[1])     || return false
    all(theta(corr)[end] .==header.theta[2])  || return false
    corr.points[1].qsmearing == header.q[1].type   || return false
    corr.points[end].qsmearing == header.q[2].type || return false
    corr.points[1].gsmearing == header.g[1].type   || return false
    corr.points[end].gsmearing == header.g[2].type || return false
    return true
end

function corr_obs(cdata::CorrData,corr::Corr;
                  real::Bool = true,
                  rw::Union{Array{Float64, 2}, Nothing}=nothing,
                  L = 1, info = false,
                  idm = nothing,  nms = Int64(maximum(cdata.vcfg)),
                  flag_strange = false,
                  skip_check = false)
   skip_check || _check_compatability(cdata,corr) || error("CorrData and Corr are incompatible")
    real ? data = cdata.re_data ./ L^3 : data = cdata.im_data ./ L^3
    nt = size(data,2)
    idm = isnothing(idm) ? Int64.(cdata.vcfg) : idm
    if isnothing(rw)
        # idm = isnothing(idm) ? collect(1:nms) : idm
        obs = [uwreal(data[:, x0], cdata.id, idm, nms) for x0 = 1:nt]
    else
        # idm = isnothing(idm) ? collect(1:nms) : idm
        data_r, W = apply_rw(data, rw, cdata.vcfg, id=cdata.id, fs=flag_strange)
        ow = [uwreal(data_r[:, x0], cdata.id, idm, nms) for x0 = 1:nt]
        W_obs = uwreal(W, cdata.id, [nms])
        obs = [ow[x0] / W_obs for x0 = 1:nt]
    end
    corr = __update__(corr,obs=obs)
    if info
        return isnothing(rw) ?  (corr,obs) : (corr,ow,W_obs)
    else
        return corr
    end
end

function corr_obs(cdata::AbstractVector{CorrData}, corr; real = true, replica = nothing, rw::Union{Vector{Array{Float64, 2}}, Nothing}=nothing, L = 1, info = false, idm = nothing, nms = 0, flag_strange = false, skip_check = false)
   skip_check || all(_check_compatability(cd,corr) for cd in cdata) || error("CorrData and Corr are incompatible")
    nrep = length(cdata)
    id = let
        ids = getfield.(cdata,:id)
        !all(ids .== ids[1]) && error("[corr_obs] IDs are not equal")
        ids[1]
    end
    vcfg = getfield.(cdata,:vcfg)
    replica = isnothing(replica) ? Int64.(maximum.(vcfg)) : replica
    nms==0 && (nms=sum(replica))
    if isnothing(idm)
        a = vcfg[1]
        for i in 2:nrep
            a = [a; a[end] .+ vcfg[i]]
        end
        idm = Int64.(a)
    end
    data = let s = real ? :re_data : :im_data
        getfield.(cdata,s)./L^3
    end
    nt = size(data[1])[2]
    if isnothing(rw)
        obs = vcat(data...) |>
            x->[uwreal(x[:, x0], id, replica, idm, nms) for x0 = 1:nt]
    else
        data_r, W = apply_rw(data, rw, vcfg, id=id, fs=flag_strange)
        ow =vcat(data_r...) |>
            x-> [uwreal(x[:, x0],id, replica, idm, nms) for x0 = 1:nt]
        W_obs =vcat([_W[1:x] for (_W,x) in zip(W,replica)]...) |>
            x->uwreal(x[idm], id,replica,idm,nms)
        obs = [ow[x0] / W_obs for x0 = 1:nt]
    end
    corr = __update__(corr,obs=obs)
    if info
        return isnothing(rw) ?  (corr,obs) : (corr,ow,W_obs)
    else
        return corr
    end
end

function corr_obs_TSM(scdata::CorrData,
                      ccdata::CorrData,
                      scorr::Corr;
                      real::Bool=true,
                      rw::Union{Array{Float64, 2}, Nothing}=nothing,
                      L::Int64=1,
                      info::Bool=false,
                      sidm::Union{Vector{Int64},Nothing}=nothing,
                      cidm::Union{Vector{Int64},Nothing}=nothing,
                      nms::Union{Int64,Nothing}=nothing,
                      flag_strange::Bool=false,
                      skip_check=false)
    # scdata is sloppy, ccdata is correction
    if scdata.id != ccdata.id
        error("Error: scdata id != ccdata id")
    end
    if scdata.header != ccdata.header # Base.:(==) and Base.:(!=) are redifined in juobs_types.jl
        error("Error: scdata header != ccdata header")
    end
    skip_check || _check_compatability(scdata,scorr) || error("CorrData and Corr are incompatible")
    id = getfield(scdata, :id)
    vcfg_sl   = getfield(scdata, :vcfg)
    vcfg_corr = getfield(ccdata, :vcfg)
    nms = isnothing(nms) ? Int64(maximum(vcfg_sl)) : nms # assuming vcfg_sl >= vcfg_corr
    sidm = isnothing(sidm) ? Int64.(vcfg_sl) : sidm
    cidm = isnothing(cidm) ? Int64.(vcfg_corr) : cidm
    data1 = real ? scdata.re_data ./ L^3 : scdata.im_data ./ L^3
    data2 = real ? ccdata.re_data ./ L^3 : ccdata.im_data ./ L^3
    nt = size(data1, 2) # 1
    if isnothing(rw)
        obs1 = [uwreal(data1[:, x0], id, sidm, nms) for x0 = 1:nt]
        obs2 = [uwreal(data2[:, x0], id, cidm, nms) for x0 = 1:nt]
    else
        data1_r, W_sl = apply_rw(data1, rw, vcfg_sl, id=id, fs=flag_strange)
        data2_r, W_corr = apply_rw(data2, rw, vcfg_corr, id=id, fs=flag_strange)
        ow1 = [uwreal(data1_r[:, x0], id, sidm, nms) for x0 = 1:nt]
        ow2 = [uwreal(data2_r[:, x0], id, cidm, nms) for x0 = 1:nt]
        W_obs_sl   = uwreal(W_sl[sidm], id, sidm,nms)
        W_obs_corr = uwreal(W_corr[sidm], id, sidm, nms)
        obs1 = [ow1[x0] / W_obs_sl for x0 = 1:nt]
        obs2 = [ow2[x0] / W_obs_corr for x0 = 1:nt]
    end
    corr = __update__(scorr, obs=obs1+obs2)
    if info
        return isnothing(rw) ?  (corr, obs1, obs2) : corr, ow1, ow2, W_obs_sl
    else
        return corr
    end
end

function corr_obs_TSM(scdata::AbstractVector{CorrData},
                      ccdata::AbstractVector{CorrData},
                      scorr::Corr;
                      real::Bool=true,
                      rw::Union{Array{Array{Float64, 2}, 1}, Nothing}=nothing,
                      L::Int64=1,
                      info::Bool=false,
                      replica_sl::Union{Vector{Int64},Nothing}=nothing,
                      sidm::Union{Vector{Int64},Nothing}=nothing,
                      cidm::Union{Vector{Int64},Nothing}=nothing,
                      nms::Union{Int64, Nothing}=nothing,
                      flag_strange::Bool=false,
                      skip_check=false)
    if any(getfield.(scdata, :id) .!= getfield.(ccdata, :id))
        error("Error: scdata id != ccdata id")
    end
    if any(getfield.(scdata, :header) .!= getfield.(ccdata, :header)) # Base.:(==) and Base.:(!=) are redifined in juobs_types.jl
        error("Error: scdata header != ccdata header")
    end
    id = getfield.(scdata, :id)
    if !all(id .== id[1])
        error("IDs are not equal")
    end
    skip_check || all(_check_compatability(cd,scorr) for cd in scdata) || error("CorrData and Corr are incompatible")
    vcfg_sl      = getfield.(scdata, :vcfg)
    replica_sl   = isnothing(replica_sl) ? Int64.(maximum.(vcfg_sl)) : replica_sl
    vcfg_corr    = getfield.(ccdata, :vcfg)
    replica_corr = Int64.(maximum.(vcfg_corr))
    nms = isnothing(nms) ? sum(replica_sl) : nms # assuming vcfg_sl >= vcfg_corr
    nr = length(vcfg_sl)
    if isnothing(sidm)
        a = vcfg_sl[1]
        for i in 2:nr
            a = [a; a[end] .+ vcfg_sl[i]]
        end
        sidm = Int64.(a)
    end
    if isnothing(cidm)
        a = vcfg_corr[1]
        for i in 2:nr
            a = [a; a[end] .+ vcfg_corr[i]]
        end
        cidm = Int64.(a)
    end
    data1 = real ? getfield.(scdata, :re_data) ./ L^3 : getfield.(scdata, :im_data) ./ L^3
    data2 = real ? getfield.(ccdata, :re_data) ./ L^3 : getfield.(ccdata, :im_data) ./ L^3
    nt = size(data1[1], 2)
    if isnothing(rw)
        tmp1 = cat(data1..., dims=1)
        tmp2 = cat(data2..., dims=1)
        obs1 = [uwreal(tmp1[:, x0], id[1], replica_sl, sidm, nms) for x0 = 1:nt]
        obs2 = [uwreal(tmp2[:, x0], id[1], replica_sl, cidm, nms) for x0 = 1:nt]
    else
        data1_r, W = apply_rw(data1, rw, vcfg_sl, id=id[1], fs=flag_strange)
        data2_r, W = apply_rw(data2, rw, vcfg_corr, id=id[1], fs=flag_strange)
        tmp1 = cat(data1_r..., dims=1)
        tmp2 = cat(data2_r..., dims=1)
        tmp_W = vcat([_W[x] for (_W,x) in zip(W,replica_sl)]...)
        ow1 = [uwreal(tmp1[:, x0], id[1], replica_sl, sidm, nms) for x0 = 1:nt]
        ow2 = [uwreal(tmp2[:, x0], id[1], replica_sl, cidm, nms) for x0 = 1:nt]
        W_obs = uwreal(tmp_W, id[1], replica_sl, nms)
        obs1 = [ow1[x0] / W_obs for x0 = 1:nt]
        obs2 = [ow2[x0] / W_obs for x0 = 1:nt]
    end
    corr = __update__(scorr, obs=obs1+obs2)
    if info
        return isnothing(rw) ?  (corr, obs1, obs2) : corr, ow1, ow2, W_obs_sl
    else
        return corr
    end
end

function read_rw(path::String; v::String="1.2")
    data = open(path, "r")
    nrw = read(data, Int32)
    if v == "1.4" || v =="1.6"
        nfct = Array{Int32}(undef, nrw)
        read!(data, nfct)
        nfct_inheader = 1
    elseif v=="1.2"
        nfct = ones(Int32, nrw)
        nfct_inheader = 0
    else
        error("Version not supported")
    end
    nsrc = Array{Int32}(undef, nrw)
    read!(data, nsrc)
    glob_head_size = 4 + 4*nrw*(nfct_inheader + 1)
    datsize = 4 + 2*8*sum(nsrc .* nfct)
    fsize = filesize(path)
    ncnfg = Int32((fsize - glob_head_size)/datsize)
    r_data = Array{Array{Float64}}(undef, nrw)
    [r_data[k] = zeros(Float64, nfct[k], nsrc[k], ncnfg) for k = 1:nrw]
    vcfg = Array{Int32}(undef, ncnfg)
    for icfg = 1:ncnfg
        vcfg[icfg] = read(data, Int32)
        for irw = 1:nrw
            for ifct = 1:nfct[irw]
                tmp = zeros(Float64, nsrc[irw])
                seek(data, position(data) + 8 * nsrc[irw])
                read!(data, tmp)
                r_data[irw][ifct, :, icfg] = tmp[:]
            end
        end
    end
    close(data)
    return r_data
end

@doc raw"""
     read_rw_openQCD2(path::String; print_info::Bool=false)

This function reads the reweighting factors generated with openQCD version 2.#.
The flag print_info if set to true print additional information for debugging
"""
function read_rw_openQCD2(path::String; print_info::Bool=false)
    data = open(path, "r")
    nrw = read(data, Int32)
    nrw = Int32(nrw / 2)
    nfct = Array{Int32}(undef, nrw)
    read!(data, nfct)
    nsrc = Array{Int32}(undef, nrw)
    read!(data, nsrc)
    null = read(data, Int32)
    if null !== Int32(0)
        error("In openQCD 2.0 this Int32 should be a zero.")
    end
    data_array = Array{Array{Float64}}(undef, nrw)
    [data_array[k] = Array{Float64}(undef, 0) for k in 1:nrw]
    vcfg = Vector{Int32}(undef, 0)
    while !eof(data)
        push!(vcfg, read(data, Int32))
        if print_info
            println("\n ######## cnfg: ", vcfg[end])
        end
        for k in 1:nrw
            read_array_rwf_dat_openQCD2(data)
            tmp_rw, n = read_array_rwf_dat_openQCD2(data)
            tmp_nfct=1.0
            for j in 1:n[1]
                tmp_nfct *= mean((exp.(.-tmp_rw[j])))
            end
            push!(data_array[k], tmp_nfct)
        end
    end
    return permutedims(hcat(data_array...), (2,1))
end

function read_array_rwf_dat_openQCD2(data::IOStream; print_info::Bool=false)
    d = read(data, Int32)
    n = Array{Int32}(undef, d)
    read!(data, n)
    size = read(data, Int32)
    m = prod(n)
    if print_info
        println("d: ", d)
        println("n: ", n)
        println("size: ", size)
        println("m: ", m)
    end
    if size == 4
        types = Int32
    elseif size == 8
        types = Float64
    elseif size == 16
        types = Float64x2
    else
        error("No type with size=$(size) supported")
    end
    tmp_data = Array{types}(undef, m)
    read!(data, tmp_data)
    res = parse_array_openQCD2(d, n, tmp_data, quadprec=true)
    return res, n
end

function parse_array_openQCD2(d, n, dat; quadprec=true)
    if d != 2
        error("dat must be a two-dimensional array")
    end
    res = Vector{Vector{Float64}}(undef, 0)
    for k in range(1,n[1])
        tmp = dat[(k-1)*n[2]+1:k*n[2]]
        if quadprec
            tmp2 = Vector{Float64}(undef, 0)
            for j in range(start=1,step=2,stop=length(tmp))
                push!(tmp2, tmp[j])
            end
            push!(res, tmp2)
        else
            push!(res, tmp)
        end
    end
    return res
end

@doc raw"""
    read_ms1(path::String; v::String="1.2")

Reads openQCD ms1 dat files at a given path. This method returns a matrix `W[irw, icfg]` that contains the reweighting factors, where
`irw` is the `rwf` index and icfg the configuration number.
The function is compatible with the output files of openQCD v=1.2, 1.4, 1.6 and 2.0. Version can be specified as argument.

Examples:
```@example
read_ms1(path)
read_ms1(path, v="1.4")
read_ms1(path, v="1.6")
read_ms1(path, v="2.0")
```
"""
function read_ms1(path::String; v::String="1.2")
    if v == "2.0"
        return read_rw_openQCD2(path)
    end
    r_data = read_rw(path, v=v)
    nrw = length(r_data)
    ncnfg = size(r_data[1])[3]
    W = zeros(Float64, nrw, ncnfg)
    [W[k, :] = prod(mean(exp.(.-r_data[k]), dims=2), dims=1) for k = 1:nrw]
    return W
end

function concat_data!(dest::CorrData, data::CorrData...)
    dest.vcfg     = vcat(dest.vcfg,   getfield.(data,:vcfg)...)
    dest.re_data  = vcat(dest.re_data,getfield.(data,:re_data)...)
    dest.im_data  = vcat(dest.im_data,getfield.(data,:im_data)...)
    aux = sortperm(dest.vcfg)
    dest.vcfg    = dest.vcfg[aux]
    dest.re_data = dest.re_data[aux,:]
    dest.im_data = dest.im_data[aux,:]
    nothing
end
