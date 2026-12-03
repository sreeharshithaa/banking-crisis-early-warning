# Early Warning Indicators of Banking Crises

**Question:** Which macro-financial variables warn of a banking crisis in advanced economies?

**Data:** World Bank World Development Indicators and the Jordà-Schularick-Taylor Macrohistory Database (Release 6). 18 advanced economies, 2001-2022.

**Method:** Panel logit model in R, with all predictors lagged one year and standard errors clustered by country.

**Main finding:** Credit growth was the strongest predictor of a banking crisis. The model ranked a crisis year above a non-crisis year 84% of the time (AUC 0.838, in-sample).

**Limitations:** Only 13 crisis events, and results are in-sample.

**Files:**
- `analysis.R`: full analysis script
- `Banking_Crisis_Early_Warning_Dissertation.pdf`: the full dissertation

**Data:** Not included. Download the World Bank and JST datasets from their websites (macrohistory.net) and place them in a folder called `data`.
