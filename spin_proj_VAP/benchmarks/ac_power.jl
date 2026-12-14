module BenchmarkPower

export require_ac_power, measure_on_ac

const AC_OFFLINE = 0x00
const AC_ONLINE = 0x01

struct SystemPowerStatus
    ac_line_status::UInt8
    battery_flag::UInt8
    battery_life_percent::UInt8
    system_status_flag::UInt8
    battery_life_time::UInt32
    battery_full_life_time::UInt32
end

function ac_line_status()
    Sys.iswindows() || return nothing
    status = Ref{SystemPowerStatus}()
    ok = ccall((:GetSystemPowerStatus, "kernel32"), Cint, (Ref{SystemPowerStatus},), status)
    return iszero(ok) ? nothing : status[].ac_line_status
end

function require_ac_power(read_ac_status=ac_line_status)
    status = read_ac_status()
    status === AC_ONLINE && return
    if status === AC_OFFLINE
        error("ベンチマークを中止しました。AC アダプターを接続してください。")
    end
    error("AC 接続を確認できないため、ベンチマークを中止しました。")
end

function measure_on_ac(run; read_ac_status=ac_line_status)
    require_ac_power(read_ac_status)
    sample = @timed run()
    require_ac_power(read_ac_status)
    return sample
end

end
