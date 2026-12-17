import ADerrors, BDIO

"""
        ObsIO_read_uwreal(fb,ws::ADerrors.wspace, mapsids::Dict{Int64, Int64},mapstrids::Dict{String,String},mapvrep::Dict{String,Vector{Int64}}; mapsrepnum::Dict{String,Vector{Int64}} = Dict{String,Vector{Int64}}())

Read a uwreal object from a bdio record. the file must be in the correct record to read the uwreal. The uwreal is added the `ws` workspace. `mapsid` maps the numeric id to a new numeric id. the new id must no exist already in `ws`.
`mapstrids` maps the string id to a new string id. the new id must not already exists in `ws`. The replica names stored in the record are kept, unless the string id is changed with `mapstrids`: then they are regenerated as `newid_r0`, `newid_r1`, ... (or taken from `ws`, if the new id already has replica names there), and a warning is printed if the stored names do not follow the default structure `id_r0`, `id_r1`, ... of the stored id. `mapvrep` allows to correct the montecarlo length of a given id. It accept a vector with the new montecarlo lengths, one for `Int64` for each replica. If the new length is larger that what is stored in the bdio, the the montecarlo lengh is extend addign gaps at the end of the montecarlo chain and the delta are rescaled accordingly. If the new length is shorter, a warning is printed and the last configurations are thrown to match the new length.

The keyword `mapsrepnum` specifies, for each string id (as stored in the bdio record), which replicas of the full ensemble are used by the stored uwreal: `mapsrepnum[id][k]` is the replica of the full ensemble that the `k`-th replica stored in the bdio record corresponds to.
It must have one entry for each replica stored in the record, with distinct values. The replicas of the full ensemble that are not listed are added as replicas made only of gaps.
Since the length of every replica of the full ensemble is needed, `mapvrep[id]` must be given for every `id` in `mapsrepnum`, and `mapvrep[id][mapsrepnum[id][k]]` is the new length of the `k`-th stored replica.
The names of the added replicas are taken from `ws`, if the id already has replica names there, otherwise they are generated as `id_r(j-1)`. Stored replica names with the default structure `id_r<n>` are replaced by the names of the new layout, while custom names follow their replica to its new position. If the resulting names are not unique, a warning is printed and they are regenerated as `id_r(j-1)`.

## example:

temp = uwreal([rand(1000),rand(500)],"temp") # numeric id 123

save_uwrea("temp.bdio",temp);

fb = BDIO_open("temp.bdio","r")
BDIO_seek!(fb);

ObsIO_read_uwreal(fb); #same ad read

##  ObsIO_read_uwreal(fb, Dict(123=>459)); #  read the uwreal and the id 123 get updated to 459
##  ObsIO_read_uwreal(fb, Dict("temp"=>"temp1")) # the id  "temp" get updated to "temp1"
##  ObsIO_read_uwreal(fb, Dict("temp"=>[1100,400])) # now the replica 1 ha 100 gaps at the end, while the last 100 measurement of replica 2 are thrown
##  ObsIO_read_uwreal(fb, Dict("temp"=>[800,1000,600]), mapsrepnum = Dict("temp"=>[2,3])) # the stored replicas become replicas 2 and 3 of a 3-replica ensemble, replica 1 is made only of gaps
"""
function ObsIO_read_uwreal(fb,ws::ADerrors.wspace,mapsids::Dict{Int64,Int64},
                        mapstrids::Dict{String,String},
                        mapvrep::Dict{String,Vector{Int64}};
                        mapsrepnum::Dict{String,Vector{Int64}} = Dict{String,Vector{Int64}}())
    mean::Float64 = let
        foo = zeros(Float64,1)
        BDIO.BDIO_read(fb,foo)
        foo[1]
    end

    nid::Int32 = let
        ifoo = zeros(Int32,1)
        BDIO.BDIO_read(fb,ifoo)
        ifoo[1]
    end

    ## if p[i] == true, then this uwreal depends on obs[j] depend
    p = [false for i in 1:ws.nob+nid]
    p[ws.nob+1:end] .= true

    d = zeros(Float64,ws.nob+nid)
    d[ws.nob+1:end] .=1.0

    nds = zeros(Int32,nid)
    BDIO.BDIO_read(fb,nds)

    nrep = zeros(Int32, nid)
    BDIO.BDIO_read(fb, nrep)

    ivrep = zeros(Int32, sum(nrep))
    BDIO.BDIO_read(fb, ivrep)

    ids  = zeros(Int32, nid)
    BDIO.BDIO_read(fb, ids)

    dfl= zeros(Float64,nid)

    itmp = zeros(Int32,nid)
    BDIO.BDIO_read(fb,itmp)
    for i in 1:2
      BDIO.BDIO_read(fb,dfl)
    end
    dfl =Vector{Vector{Float64}}(undef,nid)

    is =1
    for i in 1:nid
       ie = is + nrep[i] - 1
        if (sum(ivrep[is:ie]) != nds[i])
            throw("Replica sum does not match number of measurements")
        end
        dfl[i] = zeros(Float64, nds[i])
        BDIO.BDIO_read(fb, dfl[i])
        is = ie + 1
    end

    ids_obs = Vector{Int64}(undef,nid)
    id2str = Dict{Int64,String}();
    if BDIO.BDIO_eor(fb)
        is = 1
        for i in 1:nid
            ie = is + nrep[i] - 1
            ids_obs[i] = convert(Int64, ids[i]) |> x->get(mapsids,x,x)
            id2str[ids[i]] = ADerrors.get_name_from_id(ids_obs[i], ws)
        end
    else
        name = BDIO.BDIO_read_str(fb) #Obs name, aderros throw it away
        is = 1
        for i in 1:nid
            ie = is + nrep[i] - 1
            ifoo = zeros(Int32,1)
            BDIO.BDIO_read(fb, ifoo)
            str = BDIO.BDIO_read_str(fb)
            id2str[ids[i]] = str ## keep track of the id *inside* the record
            str = get(mapstrids,str,str)
            # Add the string id we want in the database
            ids_obs[i] = ADerrors.get_id_from_name(str, ws)
        end
        is=1
    end

    # at this point we have a complete map of the ids and string ids *inside*
    # the bdio record. For each id we build, once, the replica layout we want
    # in the database:
    #   newvrep[j] : length of the j-th replica of the new layout
    #   dst[k]     : replica of the new layout where the k-th stored replica goes
    # All the following loops read the layout from here.
    layout = Vector{Tuple{Vector{Int64},Vector{Int64}}}(undef, nid)
    is = 1
    for i in 1:nid
        ie = is + nrep[i] - 1
        str = id2str[ids[i]]
        oldvrep = convert(Vector{Int64}, ivrep[is:ie])
        if haskey(mapsrepnum, str)
            haskey(mapvrep, str) ||
                error("ID: $(str). mapsrepnum requires mapvrep to know the length of every replica")
            newvrep = mapvrep[str]
            dst = mapsrepnum[str]
            length(dst) == nrep[i] ||
                error("ID: $(str). mapsrepnum has $(length(dst)) entries, but the record has $(nrep[i]) replicas")
            (allunique(dst) && all(1 .<= dst .<= length(newvrep))) ||
                error("ID: $(str). invalid mapsrepnum $(dst) for $(length(newvrep)) replicas")
        else
            newvrep = get(mapvrep, str, oldvrep)
            dst = collect(1:min(nrep[i], length(newvrep)))
        end
        layout[i] = (newvrep, dst)
        is = ie + 1
    end

    # reorganize the data according to the layout and update the varius ids as
    # we wish, keeping in mind that the string id rules.
    is = 1
    for i in 1:nid
        ie = is +nrep[i]-1
        str = id2str[ids[i]]
        newvrep, dst = layout[i]
        oldvrep = convert(Vector{Int64}, ivrep[is:ie])
        offo = cumsum([0; oldvrep])
        offn = cumsum([0; newvrep])
        ndfl = zeros(sum(newvrep))
        for (k, j) in enumerate(dst)
            n = min(oldvrep[k], newvrep[j])
            if n < oldvrep[k]
                @warn "ID: $(str), repl $k (new repl $j). you're throwing data away"
            end
            ndfl[offn[j]+1:offn[j]+n] .= dfl[i][offo[k]+1:offo[k]+n]
        end
        # the stored deltas are rescaled by the number of measurements stored in
        # the record: rescale them once to the new number of measurements
        ndfl .*= length(ndfl)/length(dfl[i])
        if length(dst) < nrep[i]
            @warn "ID: $(str), throwing away $(nrep[i]-length(dst)) replicas"
        end
        ADerrors.add_DB(ndfl, ids_obs[i], newvrep, ws, true)
        is = ie + 1
    end

    # Here not to use ids[i]
    if BDIO.BDIO_eor(fb)
        for i in 1:nid
            newvrep, dst = layout[i]
            str = ADerrors.get_name_from_id(ids_obs[i], ws)
            v = [str*"_r"*string(j-1) for j in 1:length(newvrep)]
            ADerrors.add_repnames(ids_obs[i], ws, v, __repidc(newvrep))
        end
    else
        is = 1
        for i in 1:nid
            ie = is + nrep[i] - 1
            newvrep, dst = layout[i]
            oldvrep = convert(Vector{Int64}, ivrep[is:ie])
            same_layout = (dst == 1:nrep[i]) && (newvrep == oldvrep)

            ifoo = zeros(Int32,1)
            BDIO.BDIO_read(fb, ifoo) # numeric id in the writer's workspace: not used
            # always read every stored name and configuration index, to keep
            # the file in the correct state
            oldnames = [BDIO.BDIO_read_str(fb) for _ in 1:nrep[i]]
            idc = Vector{Int32}(undef, nds[i])
            BDIO.BDIO_read(fb, idc)

            # the replica names are kept, unless the string id is changed with
            # `mapstrids`. In that case they are regenerated for the new id and,
            # if the stored ones do not follow the default structure
            # `id_r0, id_r1, ...` of the stored id, the user is warned.
            oldstr = id2str[ids[i]]
            str = ADerrors.get_name_from_id(ids_obs[i],ws)
            has_newname = str != oldstr
            if has_newname && !__is_default_repnames(oldnames, oldstr)
                @warn "ID: $(oldstr) renamed to $(str). The stored replica names $(oldnames) do not follow the default structure $(oldstr)_r0, $(oldstr)_r1, ...: they are regenerated for $(str)"
            end
            if same_layout
                v = has_newname ? __default_repnames(ids_obs[i], ws, str, nrep[i]) : oldnames
                ridc = convert(Vector{Int64}, idc)
            else
                v = __default_repnames(ids_obs[i], ws, str, length(newvrep))
                # names with the default structure only encode the old position
                # of the replica: they are replaced by the ones of the new
                # layout. Custom names follow their replica to the new position.
                if !has_newname && !__is_default_repnames(oldnames, oldstr)
                    for (k, j) in enumerate(dst)
                        v[j] = oldnames[k]
                    end
                end
                if !allunique(v)
                    vdef = [str*"_r"*string(j-1) for j in 1:length(newvrep)]
                    @warn "ID: $(str). The replica names $(v) of the new layout are not unique: they are regenerated as $(vdef)"
                    v = vdef
                end
                ridc = __repidc(newvrep)
            end
            if (length(ridc) == 1)
                ADerrors.add_repnames(convert(Int64, ids_obs[i]), ws, v, [1,2])
            else
                ADerrors.add_repnames(convert(Int64, ids_obs[i]), ws, v, ridc)
            end
            is = ie+1
        end
    end
    return ADerrors.uwreal(mean, p, d)
end

"""
        __repidc(vrep::Vector{Int64})::Vector{Int64}

Configuration index of every measurement for replicas of length `vrep`, without gaps: `1:vrep[1]`, `1:vrep[2]`, ...
"""
__repidc(vrep::Vector{Int64})::Vector{Int64} = vcat((collect(1:n) for n in vrep)...)

"""
        __default_repnames(id::Int64, ws::ADerrors.wspace, str::AbstractString, n::Integer)::Vector{String}

Replica names for the `n` replicas of `id`: the ones already in `ws`, if `id` has `n` replica names there, otherwise `str_r0`, `str_r1`, ...
"""
function __default_repnames(id::Int64, ws::ADerrors.wspace, str::AbstractString, n::Integer)::Vector{String}
    if haskey(ws.repnam, id) && length(ws.repnam[id]) == n
        return copy(ws.repnam[id])
    end
    return [str*"_r"*string(j-1) for j in 1:n]
end

"""
        __is_default_repnames(names::Vector{String}, str::AbstractString)::Bool

`true` if `names` follow the structure of the replica names generated by default for the id `str`: every name is `str_r` followed by a replica number.
The replica numbers themselves (their values and order) are not checked.
"""
function __is_default_repnames(names::Vector{String}, str::AbstractString)::Bool
    p = str*"_r"
    return all(names) do n
        rnum = chopprefix(n, p)
        startswith(n, p) && !isempty(rnum) && all(isdigit, rnum)
    end
end

ObsIO_read_uwreal(file; kw...) = ObsIO_read_uwreal(file,
                                      ADerrors.wsg,
                                      Dict{Int64,Int64}(),
                                      Dict{String,String}(),
                                      Dict{String,Vector{Int64}}(); kw...)

ObsIO_read_uwreal(file,m::Dict{String,String}; kw...) =
    ObsIO_read_uwreal(file,
                   ADerrors.wsg,
                   Dict{Int64,Int64}(),
                   m,
                   Dict{String,Vector{Int64}}(); kw...)

ObsIO_read_uwreal(file,m::Dict{String,Vector{Int64}}; kw...) =
    ObsIO_read_uwreal(file,
                   ADerrors.wsg,
                   Dict{Int64,Int64}(),
                   Dict{String,String}(),
                   m; kw...)

ObsIO_read_uwreal(file,
               mapstrids::Dict{String,String},
               vrep::Dict{String,Vector{Int64}}; kw...) =
                   ObsIO_read_uwreal(file,
                                  ADerrors.wsg,
                                  Dict{Int64,Int64}(),
                                  mapstrids,
                                  vrep; kw...)


function ObsIO_read_next(fb; size=nothing, keys=nothing, read = ADerrors.read_uwreal)

    if size == nothing && keys == nothing
        ALPHAdobs_next_dobs(fb)
        return read(fb)
    elseif size != nothing && keys == nothing
        aw = Array{ADerrors.uwreal}(undef, size...)
        for i in 1:length(aw)
            ALPHAdobs_next_dobs(fb)
            aw[i] = read(fb)
        end
        return aw
    elseif size == nothing && keys != nothing
        aw = Dict{String, ADerrors.uwreal}()
        for i in 1:length(keys)
            ALPHAdobs_next_dobs(fb)
            aw[keys[i]] = read(fb)
        end
        return aw
    elseif size != nothing && keys != nothing
        aw = Dict{String, Array{ADerrors.uwreal}}()
        for i in 1:length(keys)
            x = Array{ADerrors.uwreal}(undef, size...)
            for j in 1:length(x)
                ALPHAdobs_next_dobs(fb)
                x[j] = read(fb)
            end
            aw[keys[i]] = x
        end
        return aw
    end

    return nothing
end
