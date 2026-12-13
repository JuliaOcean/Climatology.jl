# Time axes: stored stamps, derived regularity, cyclic (climatology) axes, bounds and positions, unit words, decimal years.
# Depends on `Dates` only. Dataset-free and reader-free (no CFTime, NCDatasets, Makie or Zarr): readers and decoders belong in extensions or adapters.
# Reached as `Climatology.TimeAxes`; nothing here is re-exported by `Climatology`. Experimental (0.x): names may change in a minor version.
#
# Note on names: Drifters.jl has an unexported `Drifters.TimeAxis`, which is a window (`initial`, `final`, `origin`, `horizon`), not a vector of stamps.
# `position` and `step` are exported by Base, so the "position" function is `stamp_position` and the step accessor is `axis_step`.
module TimeAxes

using Dates

export AbstractCalendar, Gregorian, nslots, days_in_year,
       TimeAxis, DailyAxis, MonthlyAxis, HourlyAxis, regularity, axis_step,
       CyclicAxis, slot_of,
       RULES, bounds, stamp_position,
       unit_words, decimal_year, decimal_year_legacy

## calendar

"""
    AbstractCalendar

The calendar of an axis. Only `Gregorian` exists in S1. A calendar says how many slots a cyclic axis has (`nslots`) and how long a year is
(`days_in_year`), so that CFTime calendars (`noleap`, `360_day`) can be added later without changing callers.
"""
abstract type AbstractCalendar end

"""
    Gregorian()

The proleptic Gregorian calendar of `Dates`.
"""
struct Gregorian <: AbstractCalendar end

"""
    nslots(calendar, kind) -> Int

Slots of a cyclic axis: `kind = :month` gives 12, `kind = :day` gives 366 (the leap-year rule: 29 Feb has its own slot in every year).
"""
function nslots(::Gregorian, kind::Symbol)
    kind === :month && return 12
    kind === :day && return 366
    throw(ArgumentError("nslots: unknown kind $(repr(kind)); use :month or :day"))
end

"""
    days_in_year(calendar, year) -> Int
"""
days_in_year(::Gregorian, year::Integer) = daysinyear(year)

## linear axis

const PROVENANCES = (:decoded, :raw_plus_descriptor, :assumed)

"""
    TimeAxis{T}

An axis of stored stamps (`stamps`, a sorted `Vector{T}` with `T` `Date` or `DateTime`), never a formula.

- `step`: derived from the stamps (see [`axis_step`](@ref)), a `Dates.Period` or `nothing` when irregular, or when there is only one stamp.
- `regularity` ([`regularity`](@ref)): `:regular` (regular in index and duration), `:regular_in_index` (months: one stamp per month, durations 28 to 31 days),
  or `:irregular`. One stamp gives `:irregular`, since no step can be derived.
- `provenance`: `:decoded`, `:raw_plus_descriptor` or `:assumed`, and `source` the text it came from (file and units string).

`TimeAxis(stamps; calendar, provenance, source)` derives the step. For `Date` stamps a Month step is tried first, so two stamps `1 Jan, 1 Feb`
give `Month(1)`, not `Day(31)`. A month step needs one stamp per month (or every k-th month), all on the same day of the month, or all on the last day
of the month. `DateTime` stamps are never monthly: equal gaps give a Day, Hour, Minute, Second or Millisecond step, otherwise the axis is irregular.
The named constructors `DailyAxis`, `MonthlyAxis` and `HourlyAxis` check the stamps against the step and throw an `ArgumentError` when they do not match.

```
using Climatology.TimeAxes, Dates
ax = DailyAxis(Date(2021,1,1), Date(2021,1,31))
axis_step(ax), regularity(ax)     # Day(1), :regular
```
"""
struct TimeAxis{T<:Union{Date,DateTime},C<:AbstractCalendar}
    stamps::Vector{T}
    calendar::C
    step::Union{Period,Nothing}
    regularity::Symbol
    provenance::Symbol
    source::String
end

"The step of the axis: a `Dates.Period`, or `nothing` when irregular (or with one stamp)."
axis_step(ax::TimeAxis) = ax.step

"`:regular`, `:regular_in_index` or `:irregular`, see [`TimeAxis`](@ref)."
regularity(ax::TimeAxis) = ax.regularity

Base.length(ax::TimeAxis) = length(ax.stamps)
Base.show(io::IO, ax::TimeAxis{T}) where T =
    print(io, "TimeAxis{", T, "}(", length(ax.stamps), " stamps, ", first(ax.stamps), " to ", last(ax.stamps),
          ", step ", ax.step === nothing ? "none" : ax.step, ", ", ax.regularity, ", ", ax.provenance, ")")

function check_stamps(stamps)
    isempty(stamps) && throw(ArgumentError("TimeAxis: the stamps are empty"))
    for i in 2:length(stamps)
        stamps[i] == stamps[i-1] && throw(ArgumentError("TimeAxis: duplicate stamp $(stamps[i]) at positions $(i-1) and $i"))
        stamps[i] < stamps[i-1] && throw(ArgumentError("TimeAxis: the stamps are not sorted ($(stamps[i-1]) is followed by $(stamps[i]) at position $i)"))
    end
    return stamps
end

# a Month(k) step: every k-th calendar month, one stamp each, on one day of the month or always on the last day of the month
function month_step(s::AbstractVector{Date})
    length(s) < 2 && return nothing
    mi = [12 * year(d) + month(d) for d in s]
    k = mi[2] - mi[1]
    k < 1 && return nothing
    all(i -> mi[i+1] - mi[i] == k, 1:length(mi)-1) || return nothing
    same_day = all(d -> day(d) == day(s[1]), s)
    month_end = all(d -> d == lastdayofmonth(d), s)
    return (same_day || month_end) ? Month(k) : nothing
end

function equal_gap(s::AbstractVector{T}) where T<:Union{Date,DateTime}
    length(s) < 2 && return nothing
    g = s[2] - s[1]
    return all(i -> s[i+1] - s[i] == g, 1:length(s)-1) ? g : nothing
end

# the largest natural unit that holds a gap of `ms` milliseconds
function period_of(ms::Integer)
    ms % 86_400_000 == 0 && return Day(ms ÷ 86_400_000)
    ms % 3_600_000 == 0 && return Hour(ms ÷ 3_600_000)
    ms % 60_000 == 0 && return Minute(ms ÷ 60_000)
    ms % 1_000 == 0 && return Second(ms ÷ 1_000)
    return Millisecond(ms)
end

function derive_step(s::AbstractVector{Date})
    ms = month_step(s)
    ms === nothing || return ms
    g = equal_gap(s)
    return g === nothing ? nothing : Day(Dates.value(g))
end

function derive_step(s::AbstractVector{DateTime})
    g = equal_gap(s)
    return g === nothing ? nothing : period_of(Dates.value(g))
end

regularity_of(::Nothing) = :irregular
regularity_of(::Month) = :regular_in_index
regularity_of(::Period) = :regular

function TimeAxis(stamps::AbstractVector{T}; calendar::AbstractCalendar = Gregorian(), provenance::Symbol = :assumed,
                  source::AbstractString = "") where T<:Union{Date,DateTime}
    provenance in PROVENANCES || throw(ArgumentError("TimeAxis: provenance must be one of $(PROVENANCES), got $(repr(provenance))"))
    s = collect(T, stamps)
    check_stamps(s)
    st = derive_step(s)
    return TimeAxis(s, calendar, st, regularity_of(st), provenance, String(source))
end

# the named constructors: the stamps must be consistent with the declared step; one stamp is accepted and takes the declared step
function declared_axis(s, step::Period, what::AbstractString; kw...)
    ax = TimeAxis(s; kw...)
    if length(ax.stamps) == 1
        return TimeAxis(ax.stamps, ax.calendar, step, regularity_of(step), ax.provenance, ax.source)
    end
    ax.step == step || throw(ArgumentError("$what: the stamps are not $(lowercase(what[1:end-4])) (" *
        (ax.step === nothing ? "irregular: a gap or an unequal step" : "found a step of $(ax.step)") * ")"))
    return ax
end

"""
    DailyAxis(stamps; kw...)
    DailyAxis(first::Date, last::Date; kw...)

A `Date` axis with a step of exactly `Day(1)`. A missing day is an `ArgumentError` (use `TimeAxis` to accept it as irregular).
"""
DailyAxis(s::AbstractVector{<:Date}; kw...) = declared_axis(s, Day(1), "DailyAxis"; kw...)
DailyAxis(d0::Date, d1::Date; kw...) = DailyAxis(collect(d0:Day(1):d1); kw...)

"""
    MonthlyAxis(stamps; kw...)

A `Date` axis with one stamp per calendar month (`Month(1)`), all on the same day of the month or all on the last day of the month. Regular in index, not in duration.
"""
MonthlyAxis(s::AbstractVector{<:Date}; kw...) = declared_axis(s, Month(1), "MonthlyAxis"; kw...)

"""
    HourlyAxis(stamps; kw...)
    HourlyAxis(first::DateTime, last::DateTime; kw...)

A `DateTime` axis with a step of exactly `Hour(1)`.
"""
HourlyAxis(s::AbstractVector{<:DateTime}; kw...) = declared_axis(s, Hour(1), "HourlyAxis"; kw...)
HourlyAxis(t0::DateTime, t1::DateTime; kw...) = HourlyAxis(collect(t0:Hour(1):t1); kw...)

## cyclic axis

"""
    CyclicAxis(kind; calendar = Gregorian(), reference = nothing, labels = nothing)

A cyclic (climatology) axis, declared by the caller and never detected from file stamps. `kind` is `:month` (12 slots, slot k is calendar month k) or
`:day` (366 slots, leap-year rule). `reference` is the period a climatology was computed from, `(first::Date, last::Date)`, or `nothing`.
`labels` are the stamps found in a file (year 0 for ECCO, 2005 for OCCA): kept as labels only, never used to find a slot.

`slot_of(axis, date)` gives the slot. For `:day` it is the leap-reference-year rule of `SST_timeseries.climindex`: 29 Feb is slot 60 and 1 Mar is slot 61
in every year, so after 28 Feb the slot is the day of the year plus 1 in non-leap years. The value of slot 60 (interpolated from 28 Feb and 1 Mar in the OISST code)
is the caller's business, not this module's.
"""
struct CyclicAxis{C<:AbstractCalendar}
    kind::Symbol
    slots::Int
    calendar::C
    reference::Union{Nothing,Tuple{Date,Date}}
    labels::Union{Nothing,Vector}
end

function CyclicAxis(kind::Symbol; calendar::AbstractCalendar = Gregorian(), reference = nothing, labels = nothing)
    n = nslots(calendar, kind)
    ref = nothing
    if reference !== nothing
        length(reference) == 2 || throw(ArgumentError("CyclicAxis: reference must be (first, last)"))
        r0, r1 = Date(reference[1]), Date(reference[2])
        r0 <= r1 || throw(ArgumentError("CyclicAxis: the reference period ends ($r1) before it starts ($r0)"))
        ref = (r0, r1)
    end
    lab = labels === nothing ? nothing : collect(labels)
    lab !== nothing && length(lab) != n && throw(ArgumentError("CyclicAxis: $(length(lab)) labels for $n slots"))
    return CyclicAxis(kind, n, calendar, ref, lab)
end

Base.length(ax::CyclicAxis) = ax.slots

"""
    slot_of(axis::CyclicAxis, date) -> Int

The slot (1 to `axis.slots`) of a `Date` or `DateTime`.
"""
function slot_of(ax::CyclicAxis{Gregorian}, d::Date)
    ax.kind === :month && return month(d)
    return 1 + (Date(2000, month(d), day(d)) - Date(2000, 1, 1)).value   # the same expression as SST_timeseries.climindex
end
slot_of(ax::CyclicAxis, t::DateTime) = slot_of(ax, Date(t))

## bounds and position

"The rules for the bounds of a stamp: `:calendar_month`, `:calendar_day`, `:hour_ending_at_stamp`, `:instant`, `:explicit`."
const RULES = (:calendar_month, :calendar_day, :hour_ending_at_stamp, :instant, :explicit)

# Bounds are DateTime vectors (lo, hi), whatever the stamp type: the interval is [lo, hi), or [lo, hi] for an hour ending at the stamp.
"""
    bounds(axis, rule; lo = nothing, hi = nothing) -> (lo, hi)

The two `Vector{DateTime}` of interval bounds of each stamp, by `rule`:

| rule | the stamp is | bounds |
|---|---|---|
| `:calendar_month` | the label of a calendar month (any day, any time of day) | first of the month to first of the next month |
| `:calendar_day` | a day (a `Date`, or a `DateTime` at midnight) | the day, to the next day |
| `:hour_ending_at_stamp` | the end of an hour (`DateTime` stamps) | stamp minus 1 hour to stamp |
| `:instant` | an instant | `lo == hi == stamp` |
| `:explicit` | given by the caller: keywords `lo` and `hi`, each one value per stamp, `lo <= hi` | as given |
"""
function bounds(ax::TimeAxis, rule::Symbol; lo = nothing, hi = nothing)
    s = ax.stamps
    n = length(s)
    if rule === :explicit
        (lo === nothing || hi === nothing) && throw(ArgumentError("bounds: rule :explicit needs the keywords lo and hi"))
        (length(lo) == n && length(hi) == n) ||
            throw(ArgumentError("bounds: lo and hi must have one value per stamp ($n), got $(length(lo)) and $(length(hi))"))
        l = DateTime.(lo); h = DateTime.(hi)
        i = findfirst(k -> l[k] > h[k], 1:n)
        i === nothing || throw(ArgumentError("bounds: lo exceeds hi at position $i ($(l[i]) > $(h[i]))"))
        return (l, h)
    end
    (lo === nothing && hi === nothing) || throw(ArgumentError("bounds: lo and hi are only for the rule :explicit"))
    if rule === :calendar_month
        l = [DateTime(firstdayofmonth(Date(t))) for t in s]
        return (l, l .+ Month(1))
    elseif rule === :calendar_day
        i = findfirst(t -> t isa DateTime && Time(t) != Time(0), s)
        i === nothing || throw(ArgumentError("bounds: rule :calendar_day needs midnight stamps, $(s[i]) (position $i) is not"))
        l = DateTime.(s)
        return (l, l .+ Day(1))
    elseif rule === :hour_ending_at_stamp
        eltype(s) === DateTime || throw(ArgumentError("bounds: rule :hour_ending_at_stamp needs DateTime stamps, the axis has $(eltype(s))"))
        return (s .- Hour(1), copy(s))
    elseif rule === :instant
        l = DateTime.(s)
        return (l, copy(l))
    end
    throw(ArgumentError("bounds: unknown rule $(repr(rule)); use one of $(join(repr.(RULES), ", "))"))
end

"""
    stamp_position(axis, rule; lo, hi) -> Vector{DateTime}

The position of each stamp for plotting and interpolation: the midpoint of its bounds (see [`bounds`](@ref)), or the stamp itself for `:instant`.
A day is at 12:00, and January 2021 at 2021-01-16T12:00 (15.5 days after its start). Called `stamp_position` because `position` is exported by Base.
"""
function stamp_position(ax::TimeAxis, rule::Symbol; kw...)
    l, h = bounds(ax, rule; kw...)
    return [a + Millisecond(Dates.value(b - a) ÷ 2) for (a, b) in zip(l, h)]
end

## words

"""
    unit_words(step) -> (one, many, adjective)
    unit_words(axis)

The words of a time step, for text: `Day(1)` gives `("day", "days", "daily")`, `Hour(1)` `("hour", "hours", "hourly")`, `Month(1)` `("month", "months", "monthly")`.
Any other step is an `ArgumentError`.
"""
function unit_words(step::Period)
    step == Day(1) && return (one = "day", many = "days", adjective = "daily")
    step == Hour(1) && return (one = "hour", many = "hours", adjective = "hourly")
    step == Month(1) && return (one = "month", many = "months", adjective = "monthly")
    throw(ArgumentError("unit_words: no words for a step of $step (only Day(1), Hour(1) and Month(1))"))
end
function unit_words(ax::TimeAxis)
    ax.step === nothing && throw(ArgumentError("unit_words: the axis has no step (irregular, or one stamp)"))
    return unit_words(ax.step)
end

## decimal year

"""
    decimal_year_legacy(d::Date)

`year + (dayofyear - 1) / 365.25`: exactly the formula the OISST explorer uses today for the x axis of a series. **Deprecated**: a bridge for S2a, so
that one definition replaces the copies without changing a number. Use [`decimal_year`](@ref).
"""
decimal_year_legacy(d::Date) = year(d) + (dayofyear(d) - 1) / 365.25

"""
    decimal_year(d::Date)
    decimal_year(t::DateTime)

`year + (dayofyear - 1) / daysinyear(year)`, the same as `SST_plots.decimal_years(::AbstractVector{<:Date})` in the Makie extension. The `DateTime` method adds the
fraction of the day to `dayofyear - 1`. The result moves earlier by up to 0.75 day in leap years, and later by up to 0.25 day in other years, relative to
[`decimal_year_legacy`](@ref).
"""
decimal_year(d::Date) = year(d) + (dayofyear(d) - 1) / daysinyear(d)
decimal_year(t::DateTime) = year(t) + ((dayofyear(t) - 1) + Dates.value(Time(t)) / 86_400_000_000_000) / daysinyear(t)

end # module TimeAxes
