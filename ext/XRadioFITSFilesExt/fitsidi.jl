# Reading FITS-IDI (AIPS Memo 114).
#
# There is no intermediate model here. `fitsidi2msv4` builds MSv4 datasets
# straight from the file's tables, so this file holds only what that needs:
# access primitives for cards and columns, the arithmetic the format states
# rather than stores, and one bulk reader for `UV_DATA`'s per-row columns.
#
# The file is opened memory-mapped, so a table's columns read only the rows
# indexed. That matters for `UV_DATA`, the observation itself — hundreds of
# thousands of rows of tens of kilobytes each — whose per-row columns are read
# whole and whose data matrix is read one block of rows at a time.

# ── Cards and columns ────────────────────────────────────────────────────────

# FITS pads strings two different ways and neither is visible in output: card
# values are space-padded to their field width, table string columns are
# NUL-padded to theirs. Untrimmed, both reach MSv4 coordinate labels and every
# name comparison in between.
_trim(s::AbstractString) = String(strip(s, ('\0', ' ')))
_trim(s) = _trim(string(s))

# The HDUs of a FITS-IDI file, each table's columns memory-mapped.
fitsidi_hdus(path) = fits(path; access = :mapped)

_nrows(hdu) = Int(card(hdu, "NAXIS2", 0))

# The named HDU, by trimmed `EXTNAME`, or `nothing` when the file omits it.
# FITS-IDI makes several tables optional.
function table(hdus, name::AbstractString)
    i = findfirst(hdus) do h
        haskey(h.cards, "EXTNAME") && _trim(h.cards["EXTNAME"]) == name
    end
    return i === nothing ? nothing : hdus[i]
end

# An optional table, or `nothing` where the file omits it or declares it with
# no rows: either way it states nothing.
function optional_table(hdus, name::AbstractString)
    t = table(hdus, name)
    return isnothing(t) || iszero(card(t, "NAXIS2", 0)) ? nothing : t
end

function require_table(hdus, name::AbstractString)
    t = table(hdus, name)
    t === nothing && throw(ArgumentError("FITS-IDI file has no $name table"))
    return t
end

card(hdu, key, default) = haskey(hdu.cards, key) ? hdu.cards[key] : default
card_string(hdu, key, default = "") = _trim(card(hdu, key, default))

# The `TUNIT` of the column named `name`, or `nothing` where the column has none.
# FITS makes `TUNIT` optional, so an absent one means the units are unstated
# rather than dimensionless.
function column_units(hdu, name::AbstractString)
    n = column_number(hdu, name)
    isnothing(n) && return nothing
    u = card_string(hdu, "TUNIT$n")
    return isempty(u) ? nothing : u
end

# The `n` of the column named `name` by its `TTYPEn`, or `nothing`.
function column_number(hdu, name::AbstractString)
    i = 1
    while haskey(hdu.cards, "TTYPE$i")
        card_string(hdu, "TTYPE$i") == name && return i
        i += 1
    end
    return nothing
end

column(data, name::Symbol) = getproperty(data, name)
column(data, name::Symbol, default) = haskey(data, name) ? column(data, name) : default

# A column of `leng` elements per row comes back as an `(nrows, leng)` matrix,
# but a `leng == 1` column comes back as a plain vector. `rowvalues` gives row
# `r` as a vector either way.
rowvalues(m::AbstractMatrix, r::Integer) = vec(m[r, :])
rowvalues(v::AbstractVector, r::Integer) = [v[r]]

# ── Arithmetic the format states rather than stores ──────────────────────────

"""
    IDI_MOUNTS

Maps a FITS-IDI `MNTSTA` mount code to the constructor of the
[`XRadio.AbstractMount`](@ref) it names, each taking the antenna's `STAXOF`
axis offset.
"""
const IDI_MOUNTS = Dict(
    0 => MountAltAz,
    1 => MountEquatorial,
    2 => MountOrbiting,
    3 => MountXY,
    4 => MountNasmythR,
    5 => MountNasmythL,
    6 => MountBWGR,
    7 => MountBWGL,
)

"""
    idi_mount(mntsta, staxof) -> AbstractMount

The mount an AIPS `MNTSTA` code names, carrying `staxof` as its axis offset.
"""
function idi_mount(mntsta::Integer, staxof)
    haskey(IDI_MOUNTS, Int(mntsta)) || throw(ArgumentError(
        "FITS-IDI MNTSTA $mntsta names no mount; AIPS defines " *
            join(sort(collect(keys(IDI_MOUNTS))), ", ")
    ))
    return IDI_MOUNTS[Int(mntsta)](staxof)
end

"""
    IDI_POL_PRODUCTS

Maps an AIPS polarization code, as it appears on the FITS-IDI `STOKES` axis, to
the correlation product it names — but *generically*, by receptor index rather
than by polarization: `"PP"` correlates both antennas' first receptor, `"PQ"`
the first with the second, and so on.

The circular block (-1 to -4) and the linear block (-5 to -8) collapse to the
same four products, because which polarization a receptor actually carries is a
property of the antenna, not of the correlator axis: FITS-IDI states it
per-antenna in `POLTYA`/`POLTYB`. Naming the axis `"RR"` globally is only
correct when every antenna shares a basis, and a VLBI array need not — mixing
circular- and linear-feed stations is ordinary. [`pol_labels`](@ref) resolves a
product to actual polarizations for one baseline, which is the level at which
the question has an answer.
"""
const IDI_POL_PRODUCTS = Dict(
    -1 => "PP", -2 => "QQ", -3 => "PQ", -4 => "QP",
    -5 => "PP", -6 => "QQ", -7 => "PQ", -8 => "QP",
)

# Parallel hands first, then the two cross hands. AIPS interleaves them as
# PP, QQ, PQ, QP; ordering by this rank turns one into the other, and a file
# carrying only a subset keeps the same relative order.
const _IDI_PRODUCT_RANK = Dict("PP" => 1, "PQ" => 2, "QP" => 3, "QQ" => 4)

"""
    pol_axis(no_stkd, stk_1, cdelt) -> (codes, products, permutation)

Decode a FITS-IDI `STOKES` axis into AIPS codes, generic correlation products,
and the permutation that puts the parallel hands first.

The axis is described arithmetically rather than enumerated: code `k` is
`stk_1 + (k - 1) * cdelt` for `k` in `1:no_stkd`. Products come back in the
file's own order; `products[permutation]` is the canonical order.

Errors on a code outside the AIPS correlation vocabulary. Codes 1 to 4 name
Stokes parameters I, Q, U and V, which are combinations rather than
correlations and have no receptor pattern, so a file carrying them is rejected
here rather than mislabelled.

    pol_axis(4, -1, -1) == ([-1, -2, -3, -4], ["PP", "QQ", "PQ", "QP"], [1, 3, 4, 2])
"""
function pol_axis(no_stkd::Integer, stk_1::Integer, cdelt::Integer)
    codes = [Int(stk_1) + (k - 1) * Int(cdelt) for k in 1:no_stkd]
    products = map(codes) do c
        haskey(IDI_POL_PRODUCTS, c) || throw(ArgumentError(
            "FITS-IDI STOKES axis: $c is not an AIPS correlation code (-1 to -8)"
        ))
        IDI_POL_PRODUCTS[c]
    end
    allunique(products) || throw(ArgumentError(
        "FITS-IDI STOKES axis repeats a correlation product: $products"
    ))
    perm = sortperm(products; by = p -> _IDI_PRODUCT_RANK[p])
    return codes, products, perm
end

"""
    pol_labels(products, basis1, basis2) -> Vector{String}

Resolve generic correlation products into the polarizations one baseline
actually correlates, given each antenna's receptor pair from `POLTYA`/`POLTYB`.

For two circular-feed antennas this returns the familiar `["RR", "LL", "RL",
"LR"]`. For a baseline between a circular-feed and a linear-feed station it
returns something like `["RX", "LY", "RY", "LX"]`, which is what that baseline
measures and which no array-wide axis label can express. The first letter is
`basis1`'s receptor, the second `basis2`'s.

    pol_labels(["PP", "QQ", "PQ", "QP"], ("R", "L"), ("X", "Y")) ==
        ["RX", "LY", "RY", "LX"]
"""
function pol_labels(products, basis1::NTuple{2, <:AbstractString},
        basis2::NTuple{2, <:AbstractString})
    return map(products) do p
        basis1[p[1] == 'P' ? 1 : 2] * basis2[p[2] == 'P' ? 1 : 2]
    end
end

"""
    baseline_antennas(code) -> (antenna1, antenna2)

Decode a FITS-IDI `BASELINE` value into its two `NOSTA` antenna numbers.

The column packs them as `256 * antenna1 + antenna2`, which only round-trips
for numbers below 256; arrays larger than that use a separate convention this
does not implement, so a code implying an out-of-range antenna is an error.

    baseline_antennas(258) == (1, 2)
"""
function baseline_antennas(code::Integer)
    a1, a2 = divrem(Int(code), 256)
    (1 <= a1 <= 255 && 1 <= a2 <= 255) || throw(ArgumentError(
        "FITS-IDI BASELINE $code does not decode to two antennas in 1:255"
    ))
    return a1, a2
end

"""
    channel_frequencies(ref_freq, band_freq, ch_width, no_chan, ref_pixl = 1) -> Vector{Float64}

The sky frequency of every channel of one band, in hertz: channel `c` (from 1)
is at `ref_freq + band_freq + (c - ref_pixl) * ch_width`.

`band_freq` is the band's offset from `ref_freq` and `ref_pixl` the channel,
possibly fractional, that frequency falls on (the `REF_PIXL` keyword). A
lower-sideband band carries a negative `ch_width`, so its channels run down
from the band edge.

    channel_frequencies(1e9, 0.0, 1e6, 4) == [1.0e9, 1.001e9, 1.002e9, 1.003e9]
    channel_frequencies(1e9, 0.0, 1e6, 2, 0.75) == [1.00025e9, 1.00125e9]
"""
channel_frequencies(ref_freq, band_freq, ch_width, no_chan::Integer, ref_pixl = 1) =
    ref_freq .+ band_freq .+ ((1:no_chan) .- ref_pixl) .* ch_width

"""
    signed_channel_widths(ch_width, sideband) -> Vector{Float64}

Each band's channel width, negative for a lower-sideband band, from the
`FREQUENCY` table's `CH_WIDTH` and `SIDEBAND` (`nothing` where the table has no
`SIDEBAND` column, leaving `CH_WIDTH` as written). Some writers, DiFX among them,
give a lower-sideband band `SIDEBAND = -1` and a positive `CH_WIDTH`; the channels
still run down from the band edge.

    signed_channel_widths([5e5, 5e5], [-1, 1]) == [-5e5, 5e5]
"""
signed_channel_widths(ch_width, ::Nothing) = ch_width
function signed_channel_widths(ch_width, sideband)
    length(sideband) == length(ch_width) || throw(ArgumentError(
        "FITS-IDI FREQUENCY gives $(length(sideband)) SIDEBAND values for $(length(ch_width)) bands"
    ))
    return map(ch_width, sideband) do w, s
        s == -1 && return -abs(w)
        s == 1 && w > 0 && return w
        throw(ArgumentError(
            "FITS-IDI FREQUENCY gives SIDEBAND $s with CH_WIDTH $w; a band is upper (1, positive width) or lower (-1) sideband"
        ))
    end
end

"""
    mirrored_bands(ch_width, lower_sideband) -> Vector{Bool}

Which bands store their visibilities conjugated relative to the FITS-IDI
definition: the lower-sideband ones (negative signed `ch_width`) when
`lower_sideband` is `:mirrored`, none when it is `:sky`.

    mirrored_bands([-5e5, 5e5], :mirrored) == [true, false]
"""
function mirrored_bands(ch_width, lower_sideband)
    lower_sideband in (:sky, :mirrored) || throw(ArgumentError(
        "lower_sideband must be :sky or :mirrored, got $(repr(lower_sideband))"
    ))
    return [w < 0 && lower_sideband === :mirrored for w in ch_width]
end

"""
    scan_ranges(source_id, jd; gap = 60.0) -> Vector{UnitRange{Int}}

Segment time-ordered rows into scans.

FITS-IDI records no scan number, so a scan has to be inferred: it ends where
the source changes, or where more than `gap` seconds pass between consecutive
timestamps. `jd` is in days and must already be in time order, which the `SORT`
keyword asserts and [`read_uv_rows`](@ref) does not enforce.
"""
function scan_ranges(source_id, jd; gap::Real = 60.0)
    n = length(jd)
    length(source_id) == n || throw(DimensionMismatch(
        "source_id and jd must match: $(length(source_id)) vs $n"
    ))
    n == 0 && return UnitRange{Int}[]
    gap_days = gap / 86400
    out = UnitRange{Int}[]
    start = 1
    for i in 2:n
        if source_id[i] != source_id[start] || (jd[i] - jd[i - 1]) > gap_days
            push!(out, start:(i - 1))
            start = i
        end
    end
    push!(out, start:n)
    return out
end

# ── UV_DATA's per-row columns ────────────────────────────────────────────────

# The UV_DATA column `name`, checked to hold one unscaled value per row.
# FITSFiles scales a Float32 column in Float32, too coarse for a time offset,
# so a scaled column is refused rather than read.
function _row_column(uv_hdu, name::Symbol)
    n = column_number(uv_hdu, String(name))
    scale, zero = card(uv_hdu, "TSCAL$n", 1), card(uv_hdu, "TZERO$n", 0)
    (scale == 1 && zero == 0) || throw(ArgumentError(
        "UV_DATA column $name is scaled (TSCAL $scale, TZERO $zero); this " *
            "reader reads unscaled per-row columns"
    ))
    values = column(uv_hdu.data, name)
    ndims(values) == 1 || throw(ArgumentError(
        "UV_DATA column $name holds $(size(values, 2)) values per row; this " *
            "reader reads scalar columns"
    ))
    return values
end

# Copies each column of `columns` into the vector of `outs` beside it, one row
# at a time. A row is tens of kilobytes, so reading column after column would
# page the whole file in once per column.
function _read_rows!(outs::Tuple, columns::Tuple)
    for r in eachindex(first(outs))
        map((out, col) -> out[r] = col[r], outs, columns)
    end
    return outs
end

"""
    read_uv_rows(uv_hdu) -> NamedTuple

Read the per-row columns of a `UV_DATA` table — the timestamps, baselines and
uvw coordinates, but not the visibilities.

Returns `(; jd, day, baseline, source_id, freqid, integration_time, scan, uvw)`,
one entry per row. `jd` and `day` are the timestamp FITS-IDI splits across
`DATE` and `TIME` so that the whole-day part stays exactly representable; adding
them costs precision, so callers do it once. `uvw` is `(nrows, 3)` in **seconds
of light travel**, as the file writes it. `baseline` is the packed code that
[`baseline_antennas`](@ref) unpacks.

Only `DATE`, `TIME`, `BASELINE` and the `UU`/`VV`/`WW` triple are required of a
FITS-IDI file. `source_id` and `freqid` fall back to 1, which is what a file
holding one source or one frequency setup means by omitting them.
`integration_time` and `scan` are `nothing` when the file does not state them —
the first is optional in the format, and the second is not part of it at all,
so a `SCAN` column is a correlator's own addition and is read when offered.

One pass over the file, reading only the leading bytes of each row.
"""
function read_uv_rows(uv_hdu)
    n = _nrows(uv_hdu)
    names = keys(uv_hdu.data)
    function field(name::Symbol)
        name in names || throw(ArgumentError("UV_DATA has no $name column"))
        return name
    end
    # AIPS Memo 114r makes several random parameters conditional — `SOURCE_ID`
    # only when the file holds more than one source, `FREQID` only when it holds
    # more than one setup, `INTTIM` never — and states three spellings of
    # `SOURCE_ID` to be synonymous.
    function optional_field(candidates::Symbol...)
        for name in candidates
            name in names && return name
        end
        return nothing
    end

    # UU/VV/WW carry a suffix naming the projection the correlator used. The
    # ---NCP system puts `w` on the north pole rather than on the source, so its
    # coordinates are not the ones MSv4 wants and reading them as ---SIN would
    # be wrong in silence. The VLBA archive's `-L` suffix means ---SIN in
    # seconds despite naming wavelengths, which the memo tells readers to expect.
    function uvw_field(axis::Char)
        base = string(axis, axis)
        for name in names
            full = String(name)
            startswith(full, base) || continue
            occursin("NCP", full) && throw(ArgumentError(
                "UV_DATA column $full is in the ---NCP system, whose w axis points " *
                    "at the north pole rather than at the source; this reader " *
                    "handles ---SIN"
            ))
            return name
        end
        throw(ArgumentError("UV_DATA has no $base column"))
    end

    date, time, baseline = field(:DATE), field(:TIME), field(:BASELINE)
    source = optional_field(:SOURCE_ID, Symbol("SOURCE ID"), :SOURCE)
    freqid = optional_field(:FREQID)
    inttim = optional_field(:INTTIM)
    array = optional_field(:ARRAY)
    # No FITS-IDI table records scans — AIPS Memo 114r has no scan concept at
    # all — so they are normally inferred. A correlator that writes one anyway
    # knows better than any inference, and is believed.
    scan = optional_field(:SCAN, :SCAN_NUMBER, Symbol("SCAN NO"), :SCANNO)

    uu, vv, ww = uvw_field('U'), uvw_field('V'), uvw_field('W')
    wanted = (;
        jd = (Float64, date), day = (Float64, time), baseline = (Int32, baseline),
        source_id = (Int32, source), freqid = (Int32, freqid),
        integration_time = (Float64, inttim), scan = (Int32, scan), array = (Int32, array),
        uu = (Float64, uu), vv = (Float64, vv), ww = (Float64, ww),
    )
    present = filter(k -> !isnothing(last(wanted[k])), keys(wanted))
    outs = map(k -> Vector{first(wanted[k])}(undef, n), present)
    _read_rows!(outs, map(k -> _row_column(uv_hdu, last(wanted[k])), present))
    got = NamedTuple{present}(outs)
    col(key, default = nothing) = haskey(got, key) ? got[key] : default

    uvw = hcat(got.uu, got.vv, got.ww)

    # A single array need not number itself, but two arrays sharing one
    # UV_DATA would collide in the 256*a1 + a2 baseline packing.
    if array !== nothing
        arrays = unique(got.array)
        length(arrays) == 1 || throw(ArgumentError(
            "UV_DATA spans arrays $(Int.(arrays)); this reader handles one array, " *
                "whose antenna numbering the BASELINE packing assumes"
        ))
    end

    return (;
        got.jd, got.day, got.baseline,
        source_id = col(:source_id, fill(Int32(1), n)),
        freqid = col(:freqid, fill(Int32(1), n)),
        integration_time = col(:integration_time),
        scan = col(:scan),
        uvw,
    )
end

# ── UV_DATA's data matrix ────────────────────────────────────────────────────

"""
    uv_matrix_layout(uv_hdu) -> (; ncomplex, no_stkd, no_chan, no_band)

The shape of one row's `FLUX` array, from the `MAXISn`/`CTYPEn` keywords.

FITS-IDI writes the regular axes of the data matrix fastest-varying first as
`COMPLEX`, `STOKES`, `FREQ`, `BAND`, optionally followed by degenerate `RA` and
`DEC` axes. `ncomplex` is 2 when a datum is a real and an imaginary part, and 3
when it carries a per-channel weight as well.
"""
function uv_matrix_layout(uv_hdu)
    maxis = Int(card(uv_hdu, "MAXIS", 0))
    maxis >= 4 || throw(ArgumentError(
        "UV_DATA data matrix has MAXIS = $maxis; the COMPLEX, STOKES, FREQ " *
            "and BAND axes are all required"
    ))
    for (n, want) in enumerate(("COMPLEX", "STOKES", "FREQ", "BAND"))
        got = card_string(uv_hdu, "CTYPE$n")
        got == want || throw(ArgumentError(
            "UV_DATA data-matrix axis $n is $(repr(got)), expected $(repr(want))"
        ))
    end
    axislength(n) = Int(card(uv_hdu, "MAXIS$n", 0))
    for n in 5:maxis
        axislength(n) == 1 || throw(ArgumentError(
            "UV_DATA data-matrix axis $n ($(card_string(uv_hdu, "CTYPE$n"))) has " *
                "length $(axislength(n)); only degenerate axes may follow BAND"
        ))
    end
    ncomplex = axislength(1)
    ncomplex in (2, 3) || throw(ArgumentError(
        "UV_DATA COMPLEX axis has length $ncomplex, expected 2 (real, imaginary) " *
            "or 3 (real, imaginary, weight)"
    ))
    return (; ncomplex, no_stkd = axislength(2), no_chan = axislength(3),
        no_band = axislength(4))
end

"""
    flux_element_type(uv_hdu) -> Type{<:AbstractFloat}

The floating-point type the `UV_DATA` `FLUX` column is stored in: `Float64` for
a `D`-format column, `Float32` for every other form the reader decodes,
including the integer ones, which carry fewer digits than a `Float32` holds.
"""
function flux_element_type(uv_hdu)
    haskey(uv_hdu.data, :FLUX) || throw(ArgumentError("UV_DATA has no FLUX column"))
    return eltype(uv_hdu.data.FLUX) === Float64 ? Float64 : Float32
end

"""
    read_uv_block(uv_hdu, rows; T = Float32, bands = all) -> (; flux, weight, layout, bands)

Read the data matrix and the `WEIGHT` column of the bands `bands` for a
contiguous range of `UV_DATA` rows.

`flux` is `(complex, polarization, channel, band, row)` and `weight` is
`(polarization, band, row)`, both in the file's own axis order, with band `k`
of the block being band `bands[k]` of the file; `weight` is `nothing` when the
`COMPLEX` axis is 3 and so carries the weights itself. `layout` is the
[`uv_matrix_layout`](@ref) the shapes come from.

The rows are read as one block, which is nearly the whole cost of a
conversion, so ask for a whole partition at a time. A block is
`length(rows) * (2 to 3) * no_stkd * no_chan * length(bands)` values resident,
which for a file of any size means the caller must partition rather than ask
for all of them.
"""
function read_uv_block(
        uv_hdu, rows::AbstractUnitRange{<:Integer}; T::Type = Float32,
        bands::AbstractUnitRange{<:Integer} = Base.OneTo(uv_matrix_layout(uv_hdu).no_band)
    )
    n = _nrows(uv_hdu)
    (first(rows) >= 1 && last(rows) <= n) || throw(ArgumentError(
        "UV_DATA rows $rows lie outside the table's 1:$n"
    ))
    layout = uv_matrix_layout(uv_hdu)
    (first(bands) >= 1 && last(bands) <= layout.no_band) || throw(ArgumentError(
        "UV_DATA bands $bands lie outside the data matrix's 1:$(layout.no_band)"
    ))
    data = uv_hdu.data

    haskey(data, :FLUX) || throw(ArgumentError("UV_DATA has no FLUX column"))
    perband = layout.ncomplex * layout.no_stkd * layout.no_chan
    flux = reshape(
        _band_block(data[:FLUX], "FLUX", rows, bands, perband, layout.no_band, T),
        layout.ncomplex, layout.no_stkd, layout.no_chan, length(bands), length(rows)
    )

    # AIPS Memo 114r ties the WEIGHT random parameter to the COMPLEX axis: with
    # MAXIS1 = 2 the weights have nowhere else to live and the parameter is
    # required, and with MAXIS1 = 3 they are in the data matrix and it must be
    # absent. Either mismatch means the weights are not what they appear.
    haveweight = haskey(data, :WEIGHT)
    if haveweight == (layout.ncomplex == 3)
        throw(ArgumentError(
            haveweight ?
                "UV_DATA has a WEIGHT column and a COMPLEX axis of 3, which already " *
                "carries the weights; the standard permits only one of them" :
                "UV_DATA has no WEIGHT column and a COMPLEX axis of 2, which leaves " *
                "the weights unstated; the standard requires the column"
        ))
    end
    weight = if haveweight
        reshape(
            _band_block(data[:WEIGHT], "WEIGHT", rows, bands, layout.no_stkd, layout.no_band, T),
            layout.no_stkd, length(bands), length(rows)
        )
    end

    return (; flux, weight, layout, bands)
end

# The values of bands `bands` in rows `rows` of a column holding `perband`
# values for each of `nband` bands, band slowest, as one column per row.
function _band_block(col, name, rows, bands, perband, nband, ::Type{T}) where {T}
    size(col, 2) == perband * nband || throw(ArgumentError(
        "UV_DATA $name holds $(size(col, 2)) values per row; the data-matrix " *
            "axes give $(perband * nband)"
    ))
    inner = ((first(bands) - 1) * perband + 1):(last(bands) * perband)
    return convert(Matrix{T}, permutedims(col[rows, inner]))
end
