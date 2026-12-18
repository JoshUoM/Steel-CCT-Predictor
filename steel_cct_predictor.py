"""Predict the continuous cooling transformation behaviour of low alloy
steels.
"""

# Standard library imports
import math
import warnings

# Third-party imports
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import integrate
from scipy.integrate import quad

warnings.filterwarnings("ignore", category=RuntimeWarning)
warnings.filterwarnings("ignore", category=UserWarning)


# Sub-functions used by the primary functions
def ae3_calc(comp):
    """Return the Ae3 temperature in degrees Celsius."""
    required_elements = ["C", "Si", "Mn", "Ni", "Cr"]
    for element in required_elements:
        if element not in comp:
            comp[element] = 0
    return int(
        (
            (
                1570
                - (323 * comp["C"])
                - (25 * comp["Mn"])
                + (80 * comp["Si"])
                - (3 * comp["Cr"])
                - (32 * comp["Ni"])
            )
            - 32
        )
        * (5 / 9)
    )


def ae1_calc(comp):
    """Return the Ae1 temperature in degrees Celsius."""
    required_elements = ["Si", "Mn", "Ni", "Cr"]
    for element in required_elements:
        if element not in comp:
            comp[element] = 0
    return int(
        (
            (
                1333
                - (25 * comp["Mn"])
                + (40 * comp["Si"])
                + (42 * comp["Cr"])
                - (26 * comp["Ni"])
            )
            - 32
        )
        * (5 / 9)
    )


def acm_calc(comp):
    """Return the Acm temperature in degrees Celsius."""
    carbon = comp["C"]
    chromium = comp["Cr"]
    manganese = comp["Mn"]
    molybdenum = comp["Mo"]
    nickel = comp["Ni"]
    silicon = comp["Si"]
    return int(
        224.4
        + (992.4 * carbon)
        - (465.1 * (carbon**2))
        + (46.7 * chromium)
        + (19 * carbon * chromium)
        - (6.1 * (chromium**2))
        + (7.6 * manganese)
        + (10 * molybdenum)
        - (6.8 * chromium * molybdenum)
        - (6.9 * nickel)
        + (3.7 * carbon * nickel)
        - (2.7 * chromium * nickel)
        + (0.8 * (nickel**2))
        + (16.7 * silicon)
    )


def ae3_c_calc(comp, temperature):
    """Return the carbon content of austenite in equilibrium with ferrite."""
    required_elements = ["Si", "Mn", "Ni", "Cr"]
    for element in required_elements:
        if element not in comp:
            comp[element] = 0
    return (
        ((temperature * (9 / 5)) + 32)
        - 1570
        + (25 * comp["Mn"])
        - (80 * comp["Si"])
        + (3 * comp["Cr"])
        + (32 * comp["Ni"])
    ) / (-323)


def density_f(temperature, comp, sf):
    """Return the density of ferrite in kg/m^3."""
    return (
        7875.96
        - (0.297 * temperature)
        - ((5.62 * 10 ** (-5)) * (temperature**2))
        + (
            sf
            * (
                -206.35
                + (0.00778 * temperature)
                + ((1.472 * 10 ** (-6)) * (temperature**2))
            )
        )
        - (36.86 * comp["Si"])
        - (7.24 * comp["Mn"])
    )


def density_a(temperature, comp):
    """Return the density of austenite in kg/m^3."""
    return (
        8099.79
        - (0.5060 * temperature)
        + ((-118.26 + (0.00739 * temperature)) * comp["C"])
        - (68.24 * comp["Si"])
        - (6.01 * comp["Mn"])
    )


def max_f(comp, temperature, sf):
    """Return the maximum ferrite fraction at a given temperature."""
    wf = (ae3_c_calc(comp, temperature) - comp["C"]) / (
        ae3_c_calc(comp, temperature) - sf
    )
    return (wf / density_f(temperature, comp, sf)) / (
        (wf / density_f(temperature, comp, sf))
        + ((1 - wf) / density_a(temperature, comp))
    )


def gl(length):
    """Return the log grain size from a characteristic length."""
    return -3.2877 - (6.6439 * math.log10(length * 10 ** (-3)))


def gd(diameter):
    """Return the log grain size from a grain diameter."""
    length = ((math.pi / 4) * (diameter**2)) ** (1 / 2)
    return -3.2877 - (6.6439 * math.log10(length * 10 ** (-3)))


def mass_to_mole(mass):
    """Convert a mass-percentage composition to mole fractions."""
    mol_weight = {
        "Fe": 55.85,
        "C": 12.01,
        "Si": 28.09,
        "Mn": 54.94,
        "Ni": 58.69,
        "Cr": 52,
        "Mo": 95.94,
        "W": 183.85,
        "Co": 58.93,
        "V": 50.94,
        "Nb": 92.91,
        "Cu": 63.55,
        "Al": 26.98,
        "Ti": 47.88,
        "O": 16,
        "N": 14.01,
        "B": 10.81,
        "P": 30.97,
        "S": 32.06,
        "As": 74.92,
    }
    if "Fe" not in mass:
        mass["Fe"] = 100 - sum(mass.values())
    mole_values = []
    for element in mass:
        mole_values.append(mass[element] / mol_weight[element])
    total_moles = sum(mole_values)
    moles = {}
    for index, mole in enumerate(mole_values):
        moles[list(mass.keys())[index]] = mole / total_moles
    return moles


def bs_calc(comp):
    """Return the bainite start temperature in degrees Celsius."""
    return int(
        637
        - (58 * comp["C"])
        - (35 * comp["Mn"])
        - (15 * comp["Ni"])
        - (34 * comp["Cr"])
        - (41 * comp["Mo"])
    )


def ms_calc(comp):
    """Return the martensite start temperature in degrees Celsius."""
    return int(
        561
        - (474 * comp["C"])
        - (33 * comp["Mn"])
        - (17 * comp["Ni"])
        - (17 * comp["Cr"])
        - (21 * comp["Mo"])
        - (7.5 * comp["Si"])
        + (10 * comp["Co"])
    )


def fc_calc(comp):
    """Return the ferrite transformation kinetic coefficient."""
    return np.exp(
        1
        + (6.31 * comp["C"])
        + (1.78 * comp["Mn"])
        + (0.31 * comp["Si"])
        + (1.12 * comp["Ni"])
        + (2.7 * comp["Cr"])
        + (4.06 * comp["Mo"])
    )


def pc_calc(comp):
    """Return the pearlite transformation kinetic coefficient."""
    return np.exp(
        -4.25
        + (4.12 * comp["C"])
        + (4.36 * comp["Mn"])
        + (0.44 * comp["Si"])
        + (1.71 * comp["Ni"])
        + (3.33 * comp["Cr"])
        + (5.19 * np.sqrt(comp["Mo"]))
    )


def bc_calc(comp):
    """Return the bainite transformation kinetic coefficient."""
    return np.exp(
        -10.23
        + (10.18 * comp["C"])
        + (0.85 * comp["Mn"])
        + (0.55 * comp["Ni"])
        + (0.9 * comp["Cr"])
        + (0.36 * comp["Mo"])
    )


def t0_calc(comp):
    """Return the T0 temperature in degrees Celsius."""
    delta_t_m = {
        "Si": -3,
        "Mn": -37.5,
        "Ni": -6,
        "Mo": -26,
        "Cr": -19,
        "V": -44,
        "Co": 19.5,
        "Al": 8,
        "Cu": 4.5,
    }
    delta_t_nm = {
        "Si": 0,
        "Mn": -39.5,
        "Ni": -18,
        "Mo": -17,
        "Cr": -18,
        "V": -32,
        "Co": 16,
        "Al": 15,
        "Cu": -11.5,
    }
    moles = mass_to_mole(comp)
    t0 = 970 - (80 * moles["C"] * 100) - 273.15
    for element in moles:
        if element in delta_t_m:
            delta_t_sub = (
                moles[element]
                * 100
                * ((7 * delta_t_nm[element]) + (-1 * delta_t_m[element]))
                / (7 - 1)
            )
            t0 = t0 - delta_t_sub
            return t0


def t_theta(comp, temperature):
    """Return the time required for carbon to partition."""
    c_moles = mass_to_mole(comp)["C"]
    epsilon = 0.01
    return (
        (
            math.log(1 - epsilon)
            / (
                -4.07 * (10**4)
                * (c_moles**0.635)
                * math.exp(-33598 / (8.314 * (temperature + 273.15)))
            )
        )
        ** (1 / 0.62)
    ) * 3600


def dc_lee(carbon, comp, temperature):
    """Return the carbon diffusivity in austenite in m^2/s."""
    gas_constant = 8.314 * 10 ** (-3)
    sum_k1, sum_k2 = 0, 0
    k1 = {
        "Mn": -0.0315,
        "Si": 0.0509,
        "Ni": -0.0085,
        "Cr": 0,
        "Mo": 0.3031,
        "Al": -0.0520,
    }
    k2 = {
        "Mn": -4.3663,
        "Si": 4.0507,
        "Ni": -1.2407,
        "Cr": 7.7260,
        "Mo": 12.1266,
        "Al": -6.7886,
    }
    for element in k1:
        sum_k1 = sum_k1 + k1[element] * comp[element]
        sum_k2 = sum_k2 + k2[element] * comp[element]
    diffusivity = (
        0.146
        - (0.036 * carbon * (1 - (1.075 * comp["Cr"])))
        + (sum_k1)
    ) * math.exp(
        -(144.3 - (15 * carbon) + (0.37 * (carbon**2)) + sum_k2)
        / (gas_constant * (temperature + 273.15))
    )
    return diffusivity * 10 ** (-4)


def t_diff(comp, temperature):
    """Return the carbon diffusion time."""
    width = 0.2 * 10 ** (-6)
    dc_values = []
    x_values = np.linspace(comp["C"], ae3_c_calc(comp, temperature), 20)
    for x in x_values:
        dc_values.append(
            dc_lee(x, comp, temperature)
            / (ae3_c_calc(comp, temperature) - comp["C"])
        )
    diffusivity = integrate.trapezoid(dc_values, x_values)
    return ((width**2) * math.pi * (comp["C"] - 0.03) ** 2) / (
        16
        * diffusivity
        * ((ae3_c_calc(comp, temperature) - comp["C"]) ** 2)
    )


def round_up(x):
    """Round a value up to the nearest multiple of 1000."""
    return x if x % 1000 == 0 else x + 1000 - x % 1000


def sx_eq(x):
    """Return the sigmoidal transformation fraction term."""
    return 1 / ((x ** (0.4 * (1 - x))) * ((1 - x) ** (0.4 * x)))


# Primary functions to be run by users
def cct_plotter(cct_data, comp, rates):
    """Plot the CCT curves generated by steel_cct_calculator."""
    colors = {
        "f": "steelblue",
        "p": "mediumorchid",
        "b": "chocolate",
        "bu": "sandybrown",
        "bl": "chocolate",
        "m": "mediumseagreen",
    }

    plt.figure(figsize=(12, 8))

    ae3_i, ae1_i = ae3_calc(comp), ae1_calc(comp)

    max_x = round_up(ae3_calc(comp) / min(rates))

    plt.plot(
        [0.1, max_x],
        [ae3_i, ae3_i],
        color="k",
        linestyle="--",
        linewidth=1.5,
    )
    plt.text(
        max_x * 0.1,
        ae3_i - 10,
        "$Ae_3$=" + str(ae3_i) + "\N{DEGREE SIGN}C",
        bbox={"facecolor": "white"},
        fontsize=14,
    )
    plt.plot(
        [0.1, max_x],
        [ae1_i, ae1_i],
        color="dimgray",
        linestyle="--",
        linewidth=1.5,
    )
    plt.text(
        max_x * 0.2,
        ae1_i - 10,
        "$Ae_1$=" + str(ae1_i) + "\N{DEGREE SIGN}C",
        bbox={"facecolor": "white"},
        fontsize=14,
    )

    delta_t = 1
    temperatures = np.linspace(
        ae3_i, 0, (ae3_i + 1) * int(delta_t ** (-1))
    )

    for rate in rates:
        times = []
        for temperature in temperatures[1:]:
            times.append((ae3_i - temperature) / rate)
        if rate in [0.01, 0.1, 1, 10, 100]:
            plt.plot(times, temperatures[1:], color="red", linewidth=0.75)
            plt.text(
                (ae3_i - 250) / rate,
                25,
                str(rate) + "\N{DEGREE SIGN}C/s",
                bbox={"facecolor": "white"},
                fontsize=12,
            )
        else:
            plt.plot(times, temperatures[1:], color="red", linewidth=0.25)

        for phase in ["f", "p", "bu", "bl", "m"]:
            for temperature in cct_data[rate][phase]:
                plt.scatter(
                    (ae3_i - temperature) / rate,
                    temperature,
                    color=colors[phase],
                    marker="o",
                )

    for phase in ["f", "p", "b", "m"]:
        times_i, temperatures_i = [], []
        for rate in rates:
            try:
                times_i.append((ae3_i - cct_data[rate][phase][0]) / rate)
                temperatures_i.append(cct_data[rate][phase][0])
            except IndexError:
                times_i.append(np.nan)
                temperatures_i.append(np.nan)
        plt.plot(times_i, temperatures_i, color=colors[phase])

    handles = []
    for phase in ["f", "p", "bu", "bl", "m"]:
        handles.append(mpatches.Patch(color=colors[phase], label=phase))
    plt.legend(
        handles=handles,
        loc="lower left",
        fancybox=True,
        shadow=True,
        ncol=1,
        prop={"size": 16},
    )

    plt.xlabel("Time (s)", fontsize=18)
    plt.ylabel("Temperature (\N{DEGREE SIGN}C)", fontsize=18)
    plt.xscale("log")
    plt.xlim(1, max_x)
    plt.ylim(0, ae3_i + 25)

    plt.tick_params(axis="x", labelsize=16)
    plt.tick_params(axis="y", labelsize=16)
    return


def cct_fractions(cct_data, rates):
    """Return the final constituent fractions for each cooling rate."""
    df = pd.DataFrame({"Rate": rates})
    for phase in ["f", "p", "bu", "bl", "m"]:
        fractions = []
        for rate in rates:
            fractions.append(len(cct_data[rate][phase]) / 100)
        df["X" + phase] = fractions
    fractions = []
    for n in range(len(df)):
        fractions.append(abs(round(0.99 - sum(df.iloc[n][1:]), 2)))
    df["Xa"] = fractions
    return df


# CCT calculator function
def steel_cct_calculator(comp, g, rates):
    """Calculate the CCT data for a composition and set of cooling rates."""
    elements = [
        "C",
        "Si",
        "Mn",
        "Ni",
        "Cr",
        "Mo",
        "V",
        "Cu",
        "Al",
        "Ti",
        "Co",
        "W",
        "P",
        "As",
    ]
    for element in elements:
        if element not in comp:
            comp[element] = 0

    sx_values = {}
    for x in np.linspace(0.01, 0.99, 99):
        sx_values[round(x, 2)] = quad(sx_eq, 0, round(x, 2))[0]

    ae3_i = ae3_calc(comp)
    ae1_i = ae1_calc(comp)
    pc = pc_calc(comp)
    cct_data = {}
    delta_t = 1
    t_finish = 0

    for rate in rates:
        latest_transformation = ae3_i

        comp_i = comp.copy()

        cct_data[rate] = {}
        for phase in ["f", "p", "b", "bu", "bl", "m", "a"]:
            cct_data[rate][phase] = []

        x_a, x_f, x_p, x_b, x_bu, x_bl, x_m = (
            0.99,
            0.01,
            0.01,
            0.01,
            0.01,
            0.01,
            0.01,
        )
        x_a_f, x_a_u, x_a_l = 0.99, 0.99, 0.99
        dt = delta_t / rate
        c_bu = comp_i["C"]
        c_bl = comp_i["C"]
        sf = 0.03
        sbu = 0.03
        sbl = 0.27

        while x_a > 0:
            x_a_current = x_a

            temperatures = np.linspace(
                ae3_i, 0, (ae3_i + 1) * int(delta_t ** (-1))
            )

            if x_f == 0.01:
                ae3 = ae3_calc(comp_i)
                fc = fc_calc(comp_i)
            if x_b == 0.01:
                bs = bs_calc(comp_i)
                bc = bc_calc(comp_i)
            ms = ms_calc(comp_i)
            t0 = t0_calc(comp_i)
            acm = acm_calc(comp_i)

            r_f, r_p, r_b = [], [], []

            for temperature in temperatures:
                if x_a != x_a_current:
                    break

                # FERRITE:
                if (
                    temperature <= ae3
                    and temperature > acm
                    and x_p == 0.01
                    and x_b == 0.01
                    and x_m == 0.01
                    and x_f <= max_f(comp, temperature, sf)
                    and x_a > 0
                ):
                    t_f = (
                        fc
                        / (
                            (2 ** (0.41 * g))
                            * ((ae3 - temperature) ** 3)
                            * np.exp(
                                -27500
                                / (1.987 * (temperature + 273.15))
                            )
                        )
                    ) * sx_values[round(x_f, 2)]
                    r_f.append(dt / t_f)

                    if sum(r_f) >= 1.00:
                        cct_data[rate]["f"].append(round(temperature, 1))
                        latest_transformation = temperature

                        comp_i["C"] = (
                            comp["C"]
                            + ((x_f) * (comp["C"] - sf))
                            / ((1 - x_f) * x_a_f)
                        )
                        c_bu, c_bl = comp_i["C"], comp_i["C"]

                        x_f += 0.01
                        x_a -= 0.01
                        x_a_u, x_a_l = x_a, x_a

                # PEARLITE:
                if (
                    temperature <= ae1_i
                    and x_b == 0.01
                    and x_m == 0.01
                    and x_a > 0
                ):
                    t_p = (
                        pc
                        / (
                            (2 ** (0.32 * g))
                            * ((ae1_i - temperature) ** 3)
                            * np.exp(
                                -27500
                                / (1.987 * (temperature + 273.15))
                            )
                        )
                    ) * sx_values[round(x_p, 2)]
                    r_p.append(dt / t_p)

                    if (
                        sum(r_p) >= 1.00
                        and temperature <= latest_transformation
                        and temperature
                        <= min(acm, ae3_calc(comp_i))
                    ):
                        cct_data[rate]["p"].append(round(temperature, 1))
                        latest_transformation = temperature

                        x_p += 0.01
                        x_a -= 0.01

                # BAINITE:
                if (
                    temperature <= bs
                    and temperature < t0
                    and x_m == 0.01
                    and x_a > 0
                ):
                    t_b = (
                        bc
                        / (
                            (2 ** (0.29 * g))
                            * ((bs - temperature) ** 2)
                            * np.exp(
                                -27500
                                / (1.987 * (temperature + 273.15))
                            )
                        )
                    ) * sx_values[round(x_b, 2)]
                    r_b.append(dt / t_b)

                    if (
                        sum(r_b) >= 1.00
                        and temperature <= latest_transformation
                    ):
                        cct_data[rate]["b"].append(
                            round(temperature, 1)
                        )
                        latest_transformation = temperature

                        if t_theta(comp_i, temperature) >= t_diff(
                            comp_i, temperature
                        ):
                            x_a_0 = 1
                            c_aust_u = c_bu + (
                                x_bu
                                * (c_bu - sbu)
                                / ((1 - x_bu) * x_a_u)
                            )
                            c_bl = c_aust_u
                            x_a_l = x_a - 0.01

                            comp_i["C"] = c_bl
                            cct_data[rate]["bu"].append(
                                round(temperature, 1)
                            )
                            x_bu += 0.01

                        elif t_theta(comp_i, temperature) < t_diff(
                            comp_i, temperature
                        ):
                            c_aust_l = c_bl + (
                                x_bl
                                * (c_bl - sbl)
                                / ((1 - x_bl) * x_a_l)
                            )
                            comp_i["C"] = c_aust_l
                            cct_data[rate]["bl"].append(
                                round(temperature, 1)
                            )
                            x_bl += 0.01

                        x_b += 0.01
                        x_a -= 0.01

                # MARTENSITE:
                if temperature <= ms:
                    if x_m == 0.01:
                        x_a_0 = x_a
                        delta_t_m = 215 * x_a_0

                        cct_data[rate]["m"].append(round(temperature, 1))

                        x_m += 0.01
                        x_a -= 0.01

                    elif x_m != 0.01:
                        k = -np.log(0.01) / (delta_t_m)
                        t_m = ms + (1 / k) * np.log(
                            1 - (x_m / (x_a_0 + 0.01))
                        )

                        if round(temperature, 0) == round(t_m, 0):
                            cct_data[rate]["m"].append(
                                round(temperature, 1)
                            )

                            x_m += 0.01
                            x_a -= 0.01

                if temperature <= t_finish and x_a > 0:
                    x_a = 0
                    cct_data[rate]["a"].append(round(temperature, 1))
                    break
    return cct_data
