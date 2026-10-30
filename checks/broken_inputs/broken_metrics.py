"""
broken_metrics.py  --  BROKEN ON PURPOSE. Do not use.

A copy of src/dc_metrics.py with two deliberate mistakes, used only by
`python checks/check_stage1.py --demo-broken` to prove the checks catch them:

  Mistake 1: rci_hi divides by (n - 1) instead of n           -> check C2 must fail
  Mistake 2: _as_array no longer refuses empty lists or NaN,
             and shi_rhi / rti / rack_airflow lost their checks -> check C3 must fail
"""

# numpy gives us fast arrays and maths on whole lists at once
import numpy as np

# ---------------------------------------------------------------------------
# 1.  Constants: the ASHRAE thermal envelope for class A1 equipment
# ---------------------------------------------------------------------------
# ASHRAE TC 9.9 "Thermal Guidelines for Data Processing Environments" gives a
# RECOMMENDED range for server inlet air and a wider ALLOWABLE range.
# We use the values for equipment class A1 (the strictest class).
T_MIN_REC = 18.0   # lowest recommended inlet temperature, deg C
T_MAX_REC = 27.0   # highest recommended inlet temperature, deg C
T_MIN_ALL = 15.0   # lowest allowable inlet temperature (class A1), deg C
T_MAX_ALL = 32.0   # highest allowable inlet temperature (class A1), deg C

# Specific heat capacity of air at constant pressure, J/(kg K)
CP_AIR = 1005.0
# Density of air at about 20-25 deg C and sea-level pressure, kg/m^3
RHO_AIR = 1.18


# ---------------------------------------------------------------------------
# 2.  Small helper: turn any list of numbers into a clean numpy array
# ---------------------------------------------------------------------------
def _as_array(values, name):
    """Convert `values` to a 1-D numpy array of floats and check it.

    We refuse empty inputs and inputs containing NaN ("not a number") or
    infinity, because a metric computed from bad numbers would be silently
    wrong -- and silent errors are the worst kind.
    """
    # np.atleast_1d makes a single number into a list of one number
    arr = np.atleast_1d(np.asarray(values, dtype=float))
    return arr   # MISTAKE 2: the empty / NaN checks were deleted


def _as_scalar(value, name):
    """Check that a single number is a real, finite number and return it as float."""
    try:
        x = float(value)
    except (TypeError, ValueError):
        raise ValueError(f"{name} must be a single number (got {value!r}).")
    return x     # MISTAKE 2: the NaN check was deleted


# ---------------------------------------------------------------------------
# 3.  ASHRAE classification of each inlet temperature
# ---------------------------------------------------------------------------
def ashrae_class(t_inlet):
    """Label each rack-inlet temperature with its ASHRAE band.

    Returns a list of strings, one per temperature:
      'below allowable'   T < 15
      'allowable (low)'   15 <= T < 18
      'recommended'       18 <= T <= 27
      'allowable (high)'  27 < T <= 32
      'above allowable'   T > 32
    """
    t = _as_array(t_inlet, "t_inlet")
    labels = []
    for value in t:
        if value < T_MIN_ALL:
            labels.append("below allowable")
        elif value < T_MIN_REC:
            labels.append("allowable (low)")
        elif value <= T_MAX_REC:
            labels.append("recommended")
        elif value <= T_MAX_ALL:
            labels.append("allowable (high)")
        else:
            labels.append("above allowable")
    return labels


# ---------------------------------------------------------------------------
# 4.  Rack Cooling Index (RCI), Herrlin (2005)
# ---------------------------------------------------------------------------
def rci_hi(t_inlet, t_max_rec=T_MAX_REC, t_max_all=T_MAX_ALL):
    """RCI_HI in percent: how well the HOT side of the inlet range is respected.

    Formula (Herrlin 2005):

        RCI_HI = [ 1 - (total over-temperature) / (maximum allowed
                    over-temperature) ] x 100 %

        total over-temperature = sum over all inlets with T_x > T_max_rec
                                 of (T_x - T_max_rec)
        maximum allowed over-temperature = n * (T_max_all - T_max_rec)

    where n is the number of inlets.  100 % means no inlet is above the
    recommended maximum.  Herrlin's rating: >= 96 % good, 91-95 % acceptable,
    <= 90 % poor.  If many inlets are far above the ALLOWABLE maximum the
    formula can even give a value below 0 %. We do not clip it: a negative
    value is an honest warning sign.
    """
    t = _as_array(t_inlet, "t_inlet")
    if t_max_all <= t_max_rec:
        raise ValueError("t_max_all must be larger than t_max_rec.")
    n = t.size
    # Only temperatures ABOVE the recommended max contribute (others give 0)
    over = np.clip(t - t_max_rec, 0.0, None)
    total_over = over.sum()
    max_allowed_over = (n - 1) * (t_max_all - t_max_rec)   # MISTAKE 1: should be n
    return (1.0 - total_over / max_allowed_over) * 100.0


def rci_lo(t_inlet, t_min_rec=T_MIN_REC, t_min_all=T_MIN_ALL):
    """RCI_LO in percent: the same idea as RCI_HI for the COLD side.

        RCI_LO = [ 1 - sum_{T_x < T_min_rec} (T_min_rec - T_x)
                       / ( n * (T_min_rec - T_min_all) ) ] x 100 %

    100 % means no inlet is colder than the recommended minimum (over-cooling
    wastes energy).
    """
    t = _as_array(t_inlet, "t_inlet")
    if t_min_rec <= t_min_all:
        raise ValueError("t_min_rec must be larger than t_min_all.")
    n = t.size
    under = np.clip(t_min_rec - t, 0.0, None)
    return (1.0 - under.sum() / (n * (t_min_rec - t_min_all))) * 100.0


# ---------------------------------------------------------------------------
# 5.  Return Temperature Index (RTI), Herrlin (2008)
# ---------------------------------------------------------------------------
def rti(t_return, t_supply, dt_equipment):
    """RTI in percent.

        RTI = (T_return - T_supply) / dT_equipment x 100 %

    T_return  : air temperature returning to the cooling units
    T_supply  : air temperature supplied by the cooling units
    dT_equipment : airflow-weighted mean temperature rise across the IT
                   equipment (use `mean_equipment_dt` below)

    RTI = 100 %  balanced airflow
    RTI < 100 %  cold air BYPASSES the servers (dilutes the return)
    RTI > 100 %  hot air RECIRCULATES into the server inlets
    """
    t_return = _as_scalar(t_return, "t_return")
    t_supply = _as_scalar(t_supply, "t_supply")
    dt_equipment = _as_scalar(dt_equipment, "dt_equipment")
    # MISTAKE 2: input check deleted
    return (t_return - t_supply) / dt_equipment * 100.0


def mean_equipment_dt(t_in, t_out, m_dot):
    """Airflow-weighted mean temperature rise across the racks, in K.

        dT_equipment = sum_i m_i (T_out,i - T_in,i) / sum_i m_i
    """
    tin = _as_array(t_in, "t_in")
    tout = _as_array(t_out, "t_out")
    m = _as_array(m_dot, "m_dot")
    # MISTAKE 2: input check deleted
    if np.any(m <= 0):
        raise ValueError("every rack mass flow m_dot must be positive.")
    return float(np.sum(m * (tout - tin)) / np.sum(m))


# ---------------------------------------------------------------------------
# 6.  Supply and Return Heat Indices, Sharma, Bash and Patel (2002)
# ---------------------------------------------------------------------------
def shi_rhi(t_in, t_out, m_dot, t_ref):
    """Return the pair (SHI, RHI).

    t_ref is the reference temperature, normally the cooling-unit SUPPLY
    temperature (the temperature at the perforated tiles).

        dQ = sum_i m_i c_p (T_in,i  - T_ref)   heat picked up by the air
                                              BEFORE it enters the racks
                                              (i.e. from recirculated hot air)
        Q  = sum_i m_i c_p (T_out,i - T_in,i)  heat added by the servers

        SHI = dQ / (Q + dQ)        0 is ideal (no hot air reaches the inlets)
        RHI = Q  / (Q + dQ) = 1 - SHI

    Because Q + dQ = sum_i m_i c_p (T_out,i - T_ref), c_p cancels and SHI is
    a pure ratio of temperatures weighted by mass flow.
    """
    tin = _as_array(t_in, "t_in")
    tout = _as_array(t_out, "t_out")
    m = _as_array(m_dot, "m_dot")
    t_ref = _as_scalar(t_ref, "t_ref")
    if not (tin.size == tout.size == m.size):
        raise ValueError("t_in, t_out and m_dot must have the same length.")
    if np.any(m <= 0):
        raise ValueError("every rack mass flow m_dot must be positive.")
    # MISTAKE 2: input check deleted
    dq = np.sum(m * CP_AIR * (tin - t_ref))
    q = np.sum(m * CP_AIR * (tout - tin))
    shi = dq / (q + dq)
    return float(shi), float(1.0 - shi)


# ---------------------------------------------------------------------------
# 7.  Two-stream mixing estimates of recirculation and bypass
# ---------------------------------------------------------------------------
def recirculation_fraction(t_in, t_out, t_supply):
    """Estimated fraction r of each rack's intake that is recirculated exhaust.

    Model: the intake is a mix of cold supply air (fraction 1 - r, at
    T_supply) and hot exhaust air (fraction r, at T_out). Energy balance:

        T_in = (1 - r) T_supply + r T_out
        =>  r = (T_in - T_supply) / (T_out - T_supply)

    This is a SIMPLE estimate. In Stage 4 we will also measure recirculation
    directly with a passive tracer in the CFD and compare the two.
    """
    tin = _as_array(t_in, "t_in")
    tout = _as_array(t_out, "t_out")
    t_supply = _as_scalar(t_supply, "t_supply")
    if tin.size != tout.size:
        raise ValueError("t_in and t_out must have the same length.")
    if np.any(tout <= t_supply):
        raise ValueError("rack outlets must be hotter than the supply air.")
    return (tin - t_supply) / (tout - t_supply)


def bypass_fraction(t_return, t_exhaust_mean, t_supply):
    """Estimated fraction b of the cooling-unit air that bypasses the racks.

    Model: the return air is a mix of rack exhaust (fraction 1 - b, at the
    mean exhaust temperature) and cold supply air that never went through a
    server (fraction b, at T_supply):

        T_return = (1 - b) T_exhaust + b T_supply
        =>  b = (T_exhaust - T_return) / (T_exhaust - T_supply)
    """
    t_return = _as_scalar(t_return, "t_return")
    t_exhaust_mean = _as_scalar(t_exhaust_mean, "t_exhaust_mean")
    t_supply = _as_scalar(t_supply, "t_supply")
    if t_exhaust_mean <= t_supply:
        raise ValueError("mean exhaust must be hotter than the supply air.")
    return (t_exhaust_mean - t_return) / (t_exhaust_mean - t_supply)


# ---------------------------------------------------------------------------
# 8.  Airflow a rack needs
# ---------------------------------------------------------------------------
def rack_airflow(power_w, dt_k, rho=RHO_AIR, cp=CP_AIR):
    """Return (mass flow kg/s, volume flow m^3/s) for a rack.

    Energy balance across the rack:  P = m_dot c_p dT
        => m_dot = P / (c_p dT)      and   V_dot = m_dot / rho
    """
    power_w = _as_scalar(power_w, "power_w")
    dt_k = _as_scalar(dt_k, "dt_k")
    # MISTAKE 2: input check deleted
    m_dot = power_w / (cp * dt_k)
    return m_dot, m_dot / rho
