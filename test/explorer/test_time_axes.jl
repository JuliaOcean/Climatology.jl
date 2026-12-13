# Unit tests of src/TimeAxes.jl (Dates only; no data, no downloads, no Makie): julia --startup-file=no test/explorer/test_time_axes.jl
using Test, Dates
using Climatology.TimeAxes
import Climatology
const ST = Climatology.SST_timeseries      # climindex, the daily slot rule the cyclic axis must reproduce

# the legacy expression, written out here so the test does not depend on the function under test
legacy(d) = year(d) + (dayofyear(d) - 1) / 365.25

@testset "TimeAxes" begin

    @testset "calendar" begin
        @test nslots(Gregorian(), :month) == 12 && nslots(Gregorian(), :day) == 366
        @test days_in_year(Gregorian(), 2020) == 366 && days_in_year(Gregorian(), 2021) == 365
        @test_throws ArgumentError nslots(Gregorian(), :hour)
    end

    @testset "daily axis: step, regularity, bad stamps, gaps" begin
        ax = DailyAxis(Date(2021, 1, 1), Date(2021, 1, 31))
        @test length(ax) == 31 && axis_step(ax) == Day(1) && regularity(ax) == :regular && ax.provenance === :assumed
        @test TimeAxis(collect(Date(2021, 1, 1):Day(1):Date(2021, 3, 1))).step == Day(1)
        gap = [Date(2021, 1, 1), Date(2021, 1, 2), Date(2021, 1, 4)]            # 3 Jan missing
        ax = TimeAxis(gap); @test axis_step(ax) === nothing && regularity(ax) == :irregular
        @test_throws ArgumentError DailyAxis(gap)
        @test_throws ArgumentError TimeAxis(Date[])                              # empty
        @test_throws ArgumentError TimeAxis([Date(2021, 1, 2), Date(2021, 1, 1)])   # unsorted
        @test_throws ArgumentError TimeAxis([Date(2021, 1, 1), Date(2021, 1, 1)])   # duplicate
        err = try TimeAxis([Date(2021, 1, 2), Date(2021, 1, 1)]); nothing catch e; e end
        @test occursin("not sorted", err.msg) && occursin("2021-01-02", err.msg)
        err = try TimeAxis([Date(2021, 1, 1), Date(2021, 1, 1)]); nothing catch e; e end
        @test occursin("duplicate", err.msg)
        @test_throws ArgumentError TimeAxis([Date(2021, 1, 1)]; provenance = :guessed)
        one = TimeAxis([Date(2021, 1, 1)]); @test axis_step(one) === nothing && regularity(one) == :irregular   # no step from one stamp
        @test axis_step(DailyAxis([Date(2021, 1, 1)])) == Day(1)                 # a named constructor gives its declared step
        a = TimeAxis(collect(Date(2021, 1, 1):Day(1):Date(2021, 1, 3)); provenance = :decoded, source = "f.nc: days since 1970-01-01")
        @test a.provenance === :decoded && a.source == "f.nc: days since 1970-01-01"
    end

    @testset "monthly axis: first, middle and last-of-month stamps" begin
        firsts = [Date(2021, m, 1) for m in 1:12]
        ax = MonthlyAxis(firsts); @test axis_step(ax) == Month(1) && regularity(ax) == :regular_in_index
        mids = [Date(2021, m, 15) for m in 1:12]
        @test axis_step(MonthlyAxis(mids)) == Month(1)
        # month ends: the naive stamps[i] + Month(1) == stamps[i+1] fails (31 Jan + 1 month is 28 Feb, 28 Feb + 1 month is 28 Mar)
        ends = [lastdayofmonth(Date(2021, m, 1)) for m in 1:12]
        @test ends[1:3] == [Date(2021, 1, 31), Date(2021, 2, 28), Date(2021, 3, 31)]
        @test !all(i -> ends[i] + Month(1) == ends[i+1], 1:11)
        ax = MonthlyAxis(ends); @test axis_step(ax) == Month(1) && regularity(ax) == :regular_in_index
        ends20 = [lastdayofmonth(Date(2020, m, 1)) for m in 1:12]
        @test ends20[2] == Date(2020, 2, 29) && axis_step(MonthlyAxis(ends20)) == Month(1)
        # across years, and every second month
        long = [Date(y, m, 1) for y in 2020:2022 for m in 1:12]
        @test axis_step(MonthlyAxis(long)) == Month(1) && length(long) == 36
        @test axis_step(TimeAxis([Date(2021, m, 1) for m in 1:2:11])) == Month(2)
        # a missing month, mixed days of month, a daily axis: not monthly
        @test axis_step(TimeAxis(deleteat!(copy(firsts), 5))) === nothing
        @test regularity(TimeAxis(deleteat!(copy(firsts), 5))) == :irregular
        @test_throws ArgumentError MonthlyAxis(deleteat!(copy(firsts), 5))
        @test axis_step(TimeAxis([Date(2021, 1, 1), Date(2021, 2, 15), Date(2021, 3, 1)])) === nothing
        @test_throws ArgumentError MonthlyAxis(collect(Date(2021, 1, 1):Day(1):Date(2021, 1, 5)))
        @test axis_step(TimeAxis([Date(2021, 1, 1), Date(2021, 2, 1)])) == Month(1)    # 31 days, but a month
        @test_throws ArgumentError DailyAxis(firsts)
    end

    @testset "hourly axis" begin
        ax = HourlyAxis(DateTime(2021, 1, 1, 0), DateTime(2021, 1, 2, 23))
        @test length(ax) == 48 && axis_step(ax) == Hour(1) && regularity(ax) == :regular
        @test axis_step(TimeAxis([DateTime(2021, 1, 1), DateTime(2021, 1, 2), DateTime(2021, 1, 3)])) == Day(1)   # DateTime days
        @test axis_step(TimeAxis(collect(DateTime(2021, 1, 1):Hour(6):DateTime(2021, 1, 3)))) == Hour(6)
        @test axis_step(TimeAxis([DateTime(2021, 1, 1), DateTime(2021, 1, 1, 1), DateTime(2021, 1, 1, 3)])) === nothing
        @test_throws ArgumentError HourlyAxis([DateTime(2021, 1, 1, 0), DateTime(2021, 1, 1, 1), DateTime(2021, 1, 1, 3)])
        @test_throws ArgumentError HourlyAxis(collect(DateTime(2021, 1, 1):Hour(6):DateTime(2021, 1, 3)))
    end

    @testset "monthly midpoint equals the clim_weights pos = 0.5 point" begin
        pos(y, m) = stamp_position(MonthlyAxis([Date(y, m, 1)]), :calendar_month)[1]
        @test pos(2021, 1) == DateTime(2021, 1, 16, 12)          # 15.5 days after the start
        @test pos(2021, 2) == DateTime(2021, 2, 15, 0)           # 14 days
        @test pos(2020, 2) == DateTime(2020, 2, 15, 12)          # 14.5 days
        @test pos(2021, 4) == DateTime(2021, 4, 16, 0)           # 15 days
        # the explorer's rule: day d of an n-day month is at (d - 0.5) / n of the month; the middle is at 0.5
        for (y, m) in ((2021, 1), (2021, 2), (2020, 2), (2021, 4), (2021, 12))
            n = daysinmonth(y, m)
            lo = DateTime(y, m, 1)
            frac = Dates.value(pos(y, m) - lo) / Dates.value(lo + Month(1) - lo)
            @test frac == 0.5
            @test ((Dates.value(pos(y, m) - lo) / 86_400_000) / n) == 0.5
        end
        # the stamp's own day does not matter for a calendar month
        @test stamp_position(MonthlyAxis([Date(2021, 1, 15)]), :calendar_month) == [DateTime(2021, 1, 16, 12)]
        @test stamp_position(TimeAxis([DateTime(2021, 1, 20, 7)]), :calendar_month) == [DateTime(2021, 1, 16, 12)]
    end

    @testset "bounds and position, other rules" begin
        d = DailyAxis(Date(2021, 1, 1), Date(2021, 1, 3))
        lo, hi = bounds(d, :calendar_day)
        @test lo == DateTime.(d.stamps) && hi == lo .+ Day(1)
        @test stamp_position(d, :calendar_day) == [DateTime(2021, 1, 1, 12), DateTime(2021, 1, 2, 12), DateTime(2021, 1, 3, 12)]
        @test stamp_position(d, :instant) == DateTime.(d.stamps)
        @test bounds(d, :instant) == (DateTime.(d.stamps), DateTime.(d.stamps))
        h = HourlyAxis(DateTime(2021, 1, 1, 1), DateTime(2021, 1, 1, 3))      # ERA5-style accumulations: each stamp ends its hour
        lo, hi = bounds(h, :hour_ending_at_stamp)
        @test lo == [DateTime(2021, 1, 1, 0), DateTime(2021, 1, 1, 1), DateTime(2021, 1, 1, 2)] && hi == h.stamps
        @test stamp_position(h, :hour_ending_at_stamp) == [DateTime(2021, 1, 1, 0, 30), DateTime(2021, 1, 1, 1, 30), DateTime(2021, 1, 1, 2, 30)]
        @test stamp_position(h, :instant) == h.stamps
        @test_throws ArgumentError bounds(d, :hour_ending_at_stamp)               # Date stamps
        @test_throws ArgumentError bounds(TimeAxis([DateTime(2021, 1, 1, 6)]), :calendar_day)   # not midnight
        # explicit bounds: a MITgcm average, two values; midpoint of the interval
        e = TimeAxis([Date(2021, 1, 31)])
        lo, hi = bounds(e, :explicit; lo = [DateTime(2021, 1, 1)], hi = [DateTime(2021, 2, 1)])
        @test lo == [DateTime(2021, 1, 1)] && hi == [DateTime(2021, 2, 1)]
        @test stamp_position(e, :explicit; lo = [DateTime(2021, 1, 1)], hi = [DateTime(2021, 2, 1)]) == [DateTime(2021, 1, 16, 12)]
        @test_throws ArgumentError bounds(e, :explicit)
        @test_throws ArgumentError bounds(e, :explicit; lo = [DateTime(2021, 2, 1)], hi = [DateTime(2021, 1, 1)])
        @test_throws ArgumentError bounds(e, :explicit; lo = DateTime[], hi = DateTime[])
        @test_throws ArgumentError bounds(d, :calendar_day; lo = DateTime.(d.stamps))   # lo and hi only for :explicit
        @test_throws ArgumentError bounds(d, :nonsense)
        @test Set(RULES) == Set([:calendar_month, :calendar_day, :hour_ending_at_stamp, :instant, :explicit])
    end

    @testset "cyclic axis" begin
        m = CyclicAxis(:month)
        @test length(m) == 12 && m.slots == 12 && all(slot_of(m, Date(2021, k, 17)) == k for k in 1:12)
        @test slot_of(m, DateTime(2021, 3, 31, 23)) == 3
        d = CyclicAxis(:day)
        @test length(d) == 366
        for y in (2020, 2021), dt in Date(y, 1, 1):Day(1):Date(y, 12, 31)
            @test slot_of(d, dt) == ST.climindex(month(dt), day(dt))             # the existing rule, for every date of 2020 and 2021
        end
        @test slot_of(d, Date(2021, 1, 1)) == 1 && slot_of(d, Date(2021, 2, 28)) == 59 && slot_of(d, Date(2021, 3, 1)) == 61   # 29 Feb has no date in 2021
        @test slot_of(d, Date(2020, 2, 29)) == 60 && slot_of(d, Date(2020, 3, 1)) == 61 && slot_of(d, Date(2021, 12, 31)) == 366
        @test slot_of(d, DateTime(2021, 7, 4, 15)) == slot_of(d, Date(2021, 7, 4))
        # file stamps are labels, never used for the slot
        lab = [Date(0, k, 16) for k in 1:12]
        c = CyclicAxis(:month; labels = lab, reference = (Date(1992, 1, 1), Date(2011, 12, 31)))
        @test c.labels == lab && c.reference == (Date(1992, 1, 1), Date(2011, 12, 31)) && slot_of(c, Date(2005, 7, 1)) == 7
        @test CyclicAxis(:month).reference === nothing && CyclicAxis(:month).labels === nothing
        @test_throws ArgumentError CyclicAxis(:month; labels = 1:11)
        @test_throws ArgumentError CyclicAxis(:month; reference = (Date(2011, 1, 1), Date(1992, 1, 1)))
        @test_throws ArgumentError CyclicAxis(:year)
    end

    @testset "unit_words" begin
        @test unit_words(Day(1)) == (one = "day", many = "days", adjective = "daily")
        @test unit_words(Hour(1)) == (one = "hour", many = "hours", adjective = "hourly")
        @test unit_words(Month(1)) == (one = "month", many = "months", adjective = "monthly")
        @test unit_words(DailyAxis(Date(2021, 1, 1), Date(2021, 1, 3))) == unit_words(Day(1))
        @test unit_words(MonthlyAxis([Date(2021, 1, 1), Date(2021, 2, 1)])).adjective == "monthly"
        @test unit_words(HourlyAxis(DateTime(2021, 1, 1), DateTime(2021, 1, 1, 2))).many == "hours"
        @test_throws ArgumentError unit_words(Week(1))
        @test_throws ArgumentError unit_words(TimeAxis([Date(2021, 1, 1), Date(2021, 1, 2), Date(2021, 1, 4)]))   # irregular: no step
    end

    @testset "decimal year" begin
        # the legacy function is the old formula
        for d in (Date(1982, 1, 1), Date(2000, 2, 29), Date(2020, 12, 31), Date(2021, 6, 15), Date(2021, 12, 31), Date(2024, 2, 29))
            @test decimal_year_legacy(d) == legacy(d)
        end
        @test decimal_year_legacy(Date(2021, 1, 1)) == 2021.0
        # the actual-year-length version, and the two differences the S2b release note quotes
        d1 = Date(2021, 12, 31); d2 = Date(2020, 12, 31)
        @test decimal_year(d1) == 2021 + 364 / 365 && decimal_year(d2) == 2020 + 365 / 366
        @test decimal_year(d1) - legacy(d1) ≈ 0.00068259 atol = 1e-8                    # +0.249 day
        @test (decimal_year(d1) - legacy(d1)) * 365 ≈ 0.2491 atol = 1e-4
        @test decimal_year(d2) - legacy(d2) ≈ -0.00204778 atol = 1e-8                   # -0.749 day: a leap year moves earlier
        @test (decimal_year(d2) - legacy(d2)) * 366 ≈ -0.7495 atol = 1e-4
        @test decimal_year(Date(2024, 2, 29)) == 2024 + 59 / 366                          # the Makie extension's docstring example
        @test decimal_year(Date(2021, 1, 1)) == 2021.0 && decimal_year(Date(2020, 1, 1)) == 2020.0
        # no date in 1982-2025 moves by more than 0.75 day, and the largest are the 31 Decembers of leap years
        worst = 0.0; worst_d = Date(1982, 1, 1)
        for y in 1982:2025, d in Date(y, 1, 1):Day(1):Date(y, 12, 31)
            x = abs(decimal_year(d) - legacy(d)) * daysinyear(y)
            x > worst && (worst = x; worst_d = d)
        end
        @test worst < 0.75 + 1e-9 && worst > 0.74 && month(worst_d) == 12 && day(worst_d) == 31 && isleapyear(worst_d)
        # DateTime: the fraction of the day is added
        @test decimal_year(DateTime(2021, 1, 1)) == decimal_year(Date(2021, 1, 1))
        @test decimal_year(DateTime(2021, 7, 1, 12)) ≈ decimal_year(Date(2021, 7, 1)) + 0.5 / 365 atol = 1e-12
        @test decimal_year(DateTime(2021, 7, 1, 6)) > decimal_year(Date(2021, 7, 1)) && decimal_year(DateTime(2021, 7, 1, 6)) < decimal_year(Date(2021, 7, 2))
        # the Makie extension's own scale gives the same numbers (written out here, the extension is not loaded)
        mk(d) = year(d) + (dayofyear(d) - 1) / daysinyear(d)
        @test all(decimal_year(d) == mk(d) for d in Date(2019, 1, 1):Day(1):Date(2022, 12, 31))
    end

end
