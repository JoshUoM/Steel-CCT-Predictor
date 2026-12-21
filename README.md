# CCT Predictor for Low Alloy Steels

Python code for predicting the continuous cooling transformation (CCT) behaviour of low alloy steels.

The **recommended way to use the predictor is the graphical interface** (`steel_cct_gui.py`). On Windows, two batch files let you install the required libraries and launch the application with minimal effort. Users who prefer a command-line or Python workflow can use the functions described in Section 2.

## 1. Graphical Interface (Recommended)

A Dear PyGui desktop interface is included in `steel_cct_gui.py`. It provides composition inputs, grain size and cooling-rate controls, an interactive CCT diagram, and a final constituent fractions table.

### Quick Start on Windows

1. Double-click `install.bat`. It installs [uv](https://docs.astral.sh/uv/) if needed, creates the `.venv` environment with Python 3.13, and installs all required libraries from `requirements.txt`.
2. Double-click `run_gui.bat` to start the GUI. If `.venv` is missing, `run_gui.bat` runs `install.bat` automatically.
3. Enter the alloy composition, ASTM grain size, and cooling rates in the sidebar, then click **Calculate**.

`install.bat` only needs to be run once; after that, use `run_gui.bat` to launch the application. No terminal or Python commands are required on Windows.

### Manual Setup

The project uses [uv](https://docs.astral.sh/uv/) to manage dependencies. Install uv from <https://docs.astral.sh/uv/getting-started/installation/> and run:

    uv venv --python 3.13 .venv
    uv pip install --python .venv/bin/python -r requirements.txt
    .venv/bin/python steel_cct_gui.py

On Windows, use `.venv\Scripts\python.exe` in place of `.venv/bin/python`.

The interface opens with all composition fields set to `0.000` and the default cooling rates. No calculation is run until you enter a composition and click **Calculate**.

### Using the Interface

The window is divided into an input sidebar on the left and a results area on the right.

1. **Enter the alloy composition.** Fill in the weight percentage (wt.%) of each element in the **Alloy composition** grid. Elements not present in the alloy should be left at `0.000`. Iron (Fe) is assumed to be the balance, so the total alloying content must be less than 100 wt.%, and carbon must be greater than zero.
2. **Set the process parameters.**
   - **ASTM grain size:** Enter the ASTM grain size number (at least 1), or use the `-` and `+` buttons.
   - **Cooling rates (°C/s):** Enter one or more positive cooling rates separated by commas, spaces, or new lines, for example `0.01, 0.1, 1, 10, 100`. Duplicate rates are removed and the rates are processed in ascending order.
3. **Click Calculate.** The previous diagram and fraction table are cleared immediately and the status shows `Calculating...`. Once the calculation finishes, the new CCT diagram, constituent fraction table, and status message are displayed.
4. **Use Reset defaults** to clear the composition to `0.000`, restore grain size `10`, and restore the default cooling rates:

   ```
   0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09,
   0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9,
   1, 2, 3, 4, 5, 6, 7, 8, 9, 10,
   20, 30, 40, 50, 60, 70, 80, 90, 100,
   200, 300, 400, 500
   ```

5. **Switch themes:** Use the **Light theme** checkbox in the sidebar to toggle between the dark and light interface themes. The plot, table, controls, and status colors update immediately.

### Reading the Results

- **CCT diagram:** The horizontal axis is time in seconds on a logarithmic scale, and the vertical axis is temperature in °C. Red curves are the cooling curves for each entered rate. Cooling curves are excluded from the legend to keep it readable; when present, the key rates `0.01`, `0.1`, `1`, `10`, and `100` °C/s are labelled directly on the plot at the bottom of their cooling curves. Horizontal lines mark Ae3 and Ae1, labelled at the left side of the plot on top of the lines. Coloured lines and markers show the transformation start temperatures and each modelled percentage of transformed ferrite, pearlite, upper bainite, lower bainite, and martensite. The plot supports panning and zooming, and legend entries can be clicked to hide or show individual series.
- **Final constituent fractions (X):** The table lists the final fractions for each cooling rate in columns named **Ferrite**, **Pearlite**, **Upper bainite**, **Lower bainite**, **Martensite**, and **Austenite**.
- **Status message:** Displays the calculated Ae3 and Ae1 temperatures after a successful run, or a description of the input error if validation or calculation fails.

## 2. Command-Line / Python Usage

For users who want to use the predictor directly from Python or a command-line workflow, install the dependencies as described in **Manual Setup** above, then use the model inputs and functions described below.

### Inputs

The code requires **3 inputs** in order to run. These are; **comp**, **g**, and **rates**.

#### Input 1 - comp

An input for the steel alloy composition.

Alloy composition should be inputted in a Python dictonary format, with curly brackets ({}) used to define the dictionary space. Dictionaries are made up of key:value pairs, where keys and values are separated by a colon (:), and a comma (,) is used to separate key:value pairs. In this case, alloying element symbols are inputted as the keys and their associated concentration in wt.% inputted as the values. 

An example **comp** input would be as follows:

    comp = {'C':0.1,'Si':0.2,'Mn':0.3,'Ni':0.4,'Cr':0.5,'Mo':0.6}
    
for an Fe-0.1C-0.2Si-0.3Mn-0.4Ni-0.5Cr-0.6Mo alloy.

#### Input 2 - g

An input for the austenite grain size. 

Austenite grain size should be inputted as the ASTM grain size number. Both a conversion table and equations for calculating this value from SI units can be found in ASTM E112: Standard Test Methods for Determining Average Grain Size.

An example input for **g** would be as follows:

    g = 10
    
for ASTM grain size 10.

#### Input 3 - rates

An input for the cooling rates to be tested. 

Cooling rates are to be inputted in a Python list format, with square brackets ([]) used to define the list space. Lists are made up of values separated by a comma (,). In this case, the desired cooling rates should be inputted in degrees per second (°C/s).

An example input for **rates** would be as follows:

    rates = [0.1, 1, 10, 100]
    
for cooling rates 0.1, 1, 10, and 100°C/s.

### Running the Code

The model can be run using a variety of functions. These are 'steel_cct_calculator', for predicting the CCT curves, 'cct_plotter', for plotting the CCT curves from the first function, and 'cct_fractions', for calculting the final constituent fractions at each modelled cooling rate.

#### Function 1: CCT Calculator

This function can be used to get the raw CCT data for the test, and is as follows:

    steel_cct_calculator(comp, g, rates)

Example code:

    comp = {'C':0.1,'Si':0.2,'Mn':0.3,'Ni':0.4,'Cr':0.5,'Mo':0.6}
    g = 10
    rates = [0.1, 1, 10, 100]
    
    steel_cct_calculator(comp, g, rates)
    
#### Function 2: CCT Plotter

This function can be used to plot the raw data as a CCT curve (as shown in Fig.1). The function is as follows:

    cct_plotter(cct_data, comp, rates)
    
where **cct_data** is the direct output taken from the function 'steel_cct_calculator'.

Example input:
    
    comp = {'C':0.1,'Si':0.2,'Mn':0.3,'Ni':0.4,'Cr':0.5,'Mo':0.6}
    g = 10
    rates = [0.1, 1, 10, 100]
    
    cct_data = steel_cct_calculator(comp, g, rates)
    
    cct_plotter(cct_data, comp, rates)
    
Example output:

<figure>
  <img
  src="example figures/CCT_Plotter_EXAMPLE.PNG"
  alt="."
  width="65%" 
  height="65%">
  <figcaption>Fig. 1 An example output when using the 'cct_plotter' function. Each dot represents a percentage of constituent transformed. Constituent nomenclature is as follows: f - ferrite, p - pearlite, bu - upper bainite, bl - lower bainite, m - martensite.</figcaption>
</figure>

&nbsp;
   
#### Function 3: CCT Fractions

This function can be used to output the final constituent fractions, X, from the modelled CCT curves (as shown in Fig. 2) and is used as follows:

    cct_fractions(cct_data, rates)
    
where **cct_data** is the direct output from function 'steel_cct_calculator'.

Example input:

    comp = {'C':0.1,'Si':0.2,'Mn':0.3,'Ni':0.4,'Cr':0.5,'Mo':0.6}
    g = 10
    rates = [0.1, 1, 10, 100]
    
    cct_data = steel_cct_calculator(comp, g, rates)
    
    cct_fractions(cct_data, rates)
    
Example output:

<figure>
  <img
  src="example figures/CCT_Fractions_EXAMPLE.PNG"
  alt="."
  width="30%" 
  height="30%">
  <figcaption>Fig. 2 An example output when using the 'cct_fractions' function. Output are the final fractions, X, for each constituent. Constituent nomenclature is as follows: f - ferrite, p - pearlite, b - bainite, bu - upper bainite, bl - lower bainite, m - martensite, a - austenite.</figcaption>
</figure>

&nbsp;
