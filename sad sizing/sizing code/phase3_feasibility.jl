module Phase3Feasibility

using TASOPT
import ..GrobInstallation.CSVEngine
include(TASOPT.__TASOPTindices__)

# Dry, level, zero-wind planning model. Keep the saved mission untouched.
function takeoff(ac, deck; obstacle_height_ft=35.0)
    trial = deepcopy(ac)
    p, a, e = trial.parg, trial.para, trial.pare
    wing, vt = trial.wing, trial.vtail
    ip = iptakeoff
    weight, area, rho = trial.parm[imWTO,1], wing.layout.S, e[ierho0,ip,1]
    clmax = a[iaclpmax,iprotate,1]*cosd(wing.layout.sweep)^2
    speed = 1.2sqrt(2weight/(rho*area*clmax))
    q = 0.5rho*speed^2
    a[iaCL,ip,1] = weight/(q*area)
    a[iaMach,ip,1] = e[ieM0,ip,1] = speed/e[iea0,ip,1]
    e[ieu0,ip,1] = speed
    a[iaReunit,ip,1] = rho*speed/e[iemu0,ip,1]
    TASOPT.balance_aircraft!(trial,1,ip,1.0,1.0,0.5,"CL_htail")
    TASOPT.aircraft_drag!(trial,1,ip,false)
    drag = q*area*a[iaCD,ip,1] # Takeoff aero, trimmed, gear retracted.
    height_ft = a[iaalt,ip,1]/ft_to_m
    thrust(v) = min(CSVEngine.lookup(deck,height_ft,v/e[iea0,ip,1],last(deck.power)).thrust_N,
        CSVEngine.TAKEOFF_THRUST_LIMIT_LBF*lbf_to_N)
    static_thrust, v2_thrust = thrust(0.0), thrust(speed)
    dead_cd = p[igcdefan]*pi*p[igdfan]^2/(4area)
    dead_drag = q*area*dead_cd
    tail_force = (v2_thrust+dead_drag)*abs(p[igyeng])/(vt.layout.box_x-a[iaxCG,ip,1])
    trim_drag = tail_force^2/(q*pi*0.8*vt.layout.AR*vt.layout.S)
    sin_oei = ((p[igneng]-1)*v2_thrust-drag-dead_drag-trim_drag)/weight
    oei_gradient = abs(sin_oei) < 1 ? sin_oei/sqrt(1-sin_oei^2) : NaN

    # Ground roll uses TASOPT's zero-lift rolling assumption and low-speed drag.
    a[iaCL,ip,1] = a[iaCLh,ip,1] = 0.0
    TASOPT.aircraft_drag!(trial,1,ip,false)
    roll_cd = a[iaCD,ip,1]+p[igCDgear]
    thrust_slope = (static_thrust-v2_thrust)/speed^2
    mass = weight/TASOPT.gee
    aeo_a = p[igneng]*static_thrust/mass-p[igmuroll]*TASOPT.gee
    aeo_b = (p[igneng]*thrust_slope+0.5rho*area*roll_cd)/mass
    oei_a = (p[igneng]-1)*static_thrust/mass-p[igmuroll]*TASOPT.gee
    oei_b = ((p[igneng]-1)*thrust_slope+
        0.5rho*area*(roll_cd+dead_cd+trim_drag/(q*area)))/mass
    brake_a = p[igmubrake]*TASOPT.gee
    brake_b = -0.5rho*area*(roll_cd+p[igneng]*dead_cd+p[igCDspoil])/mass

    # Integral of v/(a-b*v^2); reject insufficient acceleration without clipping.
    function ground_distance(vlo,vhi,acceleration,slope)
        min(acceleration-slope*vlo^2,acceleration-slope*vhi^2) > 0 || return Inf
        abs(slope) < 1e-12 && return (vhi^2-vlo^2)/(2acceleration)
        return log((acceleration-slope*vlo^2)/(acceleration-slope*vhi^2))/(2slope)
    end
    screen_distance(sine) = 0 < sine < 1 ? obstacle_height_ft*ft_to_m*sqrt(1-sine^2)/sine : Inf
    gear_drag = q*area*p[igCDgear]
    aeo_air = screen_distance((p[igneng]*v2_thrust-drag-gear_drag)/weight)
    oei_air = screen_distance(sin_oei-gear_drag/weight)
    # Two seconds for rotation; two seconds at decision speed before braking.
    aeo_distance = ground_distance(0.0,speed,aeo_a,aeo_b)+2speed+aeo_air
    go(v1) = ground_distance(0.0,v1,aeo_a,aeo_b)+
        ground_distance(v1,speed,oei_a,oei_b)+2speed+oei_air
    stop(v1) = ground_distance(0.0,v1,aeo_a,aeo_b)+
        2v1+ground_distance(0.0,v1,brake_a,brake_b)
    lo, hi = 0.0, speed
    for _ in 1:40
        v1 = (lo+hi)/2
        if go(v1) > stop(v1); lo = v1; else; hi = v1; end
    end
    v1 = (lo+hi)/2
    oei_distance, stop_distance = go(v1), stop(v1)
    tofl_ft = max(1.15aeo_distance,oei_distance,stop_distance)/ft_to_m
    return (;oei_gradient,tofl_ft,v1_m_s=v1,v2_m_s=speed,
        aeo_35ft_ft=aeo_distance/ft_to_m,oei_35ft_ft=oei_distance/ft_to_m,
        accelerate_stop_ft=stop_distance/ft_to_m)
end

end
