# Water Doesn't Burn, but Snags Do: Using FFE-FVS to Estimate Wildfire and Prescribed Fire Where Beaver Dam Analogs Flood Zena Creek, Central Idaho

**Liam Getzloff** | Modeling Term Project | 12/17/2026

---

## 1. Introduction

Western forests are burning more severely. The area burned at high severity each year grew eightfold from 1985 to 2017, in step with warmer, drier fire seasons (Parks & Abatzoglou, 2020). Riparian corridors have a lot riding on that trend. They shade streams, feed them large wood and keep the water cold enough for salmonids, and they often burn differently from the slopes around them (Dwire & Kauffman, 2003). After wildfire, summer stream temperatures can stay high for at least a decade (Dunham et al., 2007).

Enter the beaver, or at least a convincing imitation. Beaver dam analogs (BDAs) raise water tables and reconnect floodplains (Pollock et al., 2014; Wheaton et al., 2019). It turns out beavers are rather good at fighting fire. Across five large western wildfires, beaver-dammed corridors lost far less greenness than similar undammed ones (Fairfax & Whittle, 2020). In three 2020 Rocky Mountain megafires, 89% of beaver-dammed riverscape area served as fire refugia, against 60% of undammed riverscape (Fairfax et al., 2024). Small wonder the Joint Fire Science Program's "From Flames to Fish" project at Zena Creek Ranch, Idaho, treats BDAs as tools for both channel restoration and fire risk mitigation (Pierce et al., 2025).

While water doesn't burn, sudden inundation has the potential to alter fuel loading in nuanced ways. Raise the water table under a conifer that cannot tolerate wet roots, and the tree may die. Douglas-fir, lodgepole pine and Engelmann spruce seedlings did not survive four weeks underwater (McCaughey & Weaver, 1991). In mature trees, tolerance depends on species, age, and the timing and length of flooding (Kozlowski, 1997; Whitlow & Harris, 1979). A drowned tree becomes a snag, and a snag is surface fuel waiting on gravity. Beetle-killed pine stands show how that scene can take place: 15–20 years on, canopy fuels had dropped and coarse woody fuels had built up (Hansen et al., 2015). So here is my question: what would burning look like where the water rises post BDA implementation (assuming they have some permanence), as wildfire or prescribed fire, now and for decades after? The answer bears on where BDAs belong in fire-prone forests, and on whether wetting that buffers wildfire also alters the window for prescribed fire.

Zena Creek, a Secesh River tributary in central Idaho's ponderosa pine–mixed conifer forest, is a fine place to find out. A lidar relative elevation model shows the flooded footprint growing quickly with stage. Near the Road cross section, a 0.5 m rise floods about 0.03 ha beyond the channel, and a 1.0 m rise floods 0.21 ha (personal tinkering). Fieldwork in 2027 will watch the first flooded seasons, but decades of fuel change call for a model. This report profiles the Fire and Fuels Extension to the Forest Vegetation Simulator (FFE-FVS; Reinhardt & Crookston, 2003; Rebain, 2010) for the job. FFE-FVS knows nothing about water but plenty about fuel moisture, and that is the door the BDA walks through. The fun is asking a fire model about a place it has never seen flooded.

## 2. Model Description

**What it is.** The Forest Vegetation Simulator (FVS) is the U.S. Forest Service's national individual-tree, distance-independent growth and yield model (Crookston & Dixon, 2005; Dixon, 2002). It thinks in tree lists: each record stands for some number of trees per acre, each with a species, diameter at breast height (DBH), height, and crown ratio. Regional variants supply the growth, mortality and crown equations. The Central Idaho (CI) variant knows 17 species plus two catch-all groups, among them ponderosa pine, Douglas-fir, grand fir, lodgepole pine, Engelmann spruce, subalpine fir, quaking aspen and black cottonwood (FVS Staff, 2008). It steps stands forward in multi-year cycles. The Fire and Fuels Extension (FFE) adds snags and fuels and connects them to established fire behavior and fire effects models (Reinhardt & Crookston, 2003; Rebain, 2010). FFE is modest about its reach. It operatres at the stand level and predicts neither whether a fire starts nor how it moves between stands. The code is public domain (USDA Forest Service, 2026). It runs from plain-text keyword files and reads and writes SQLite databases, which makes it pleasantly easy to drive from R (hopefully).

**Processes as a storage–flux model.** At its heart, FFE is a careful accountant for dead wood, and a box model of exactly the kind built in this class (Figure 1). Its ledger holds live trees; snags by species and DBH class, each hard or soft; down woody fuels in nine size classes from <0.25 in (0.6 cm) to >50 in (127 cm), each hard or soft; litter; and duff. Once a year it moves mass between the accounts. For one snag cohort and one fuel class $j$:

$$\frac{dS}{dt} = M(t) - fS$$

$$\frac{dW_j}{dt} = \phi_j fS + L_j(t) - k_j W_j - C_j(t)$$

$$\frac{dD}{dt} = \sum_j p_j k_j W_j - k_D D - C_D(t)$$

Here $S$ is snag mass and $M$ is mortality input, background or fire-caused; trees already dead at inventory enter $S$ directly. $f$ is the snag fall rate. FFE sets $f$ by species and diameter, so it is a single rate here only for clarity. It also forces the last 5% of a cohort down by a set snag age (SNAGFALL keyword). $\phi_j$ routes fallen snag mass to size classes, $L_j$ is crown and litter fall, and $k_j$ is the first-order decay rate (FUELDCAY; one rate covers all wood over 3 in). $p_j$ is the fraction of decayed mass that becomes duff, with the rest lost to the air (DUFFPROD). $C$ is consumption by fire. A fuel pool with no new deposits drains like a leaky bucket, a linear reservoir with $W_j(t) = W_j(0)\,e^{-k_j t}$ and residence time $1/k_j$. Snags also move from hard to soft as they decay (SNAGDCAY), and they fall into the matching hard or soft pool.

**Fire behavior and effects.** With the books balanced, FFE asks what a fire would do. From the surface fuel loads and stand cover, it selects fire behavior fuel models. It then computes surface spread and flame length (Rothermel, 1972), crown fire initiation (Van Wagner, 1977), and the torching and crowning indices: the 20-ft wind speeds at which those crown fire types begin (Scott & Reinhardt, 2001). Canopy fuels come from crown biomass of the live trees. Canopy base height is the lowest height at which the canopy fuel profile exceeds 0.011 kg m⁻³ (30 lb ac⁻¹ ft⁻¹). A simulated burn (SIMFIRE) takes a year, wind speed, temperature, fuel moistures and season, which is all it needs to tell a summer wildfire from a fall prescribed burn. It then uses FOFEM methods to kill trees and consume fuel (Reinhardt et al., 1997). FFE can also report potential fire under preset severe and moderate weather (POTFIRE).

**Inputs, parameters and forcings.** The inventory is the initial condition. Decay, fall and duff-production rates are parameters. Fuel moisture, wind, temperature and burn season are external forcings, set by keyword (MOISTURE, SIMFIRE). The puzzle at the center of this project is that FFE simulates no water at all. A BDA can come in only through the fuel moisture door, which field measurements fill zone by zone. Trees that die after the water rises enter the tree list with dead history codes, and FFE turns them into initial snags; the model is never asked to predict which trees die.

**Uses for similar applications.** FFE-FVS has visited pieces of this problem before. Van de Water and North (2011) used it to compare fuels and potential fire behavior in 36 paired riparian and upland plots in the Sierra Nevada. Hansen et al. (2015) used it in ponderosa pine 15–20 years after bark beetle mortality, the closest analog to trees dying in place and falling as fuel. They found lower canopy bulk density, base height and cover, but higher woody fuel loads. Johnson et al. (2020) projected coarse woody debris accumulation after post-fire salvage. Kennedy et al. (2021) showed that FFE's post-fire fuel predictions are sensitive to its snag and decay parameters.

**Limits.** FFE is non-spatial within a stand. It has no soil moisture or hydrology, and its moisture inputs ignore canopy loss. Willows and other shrubs appear only as fuel cover, and flooding is not a way to die in FFE. Rather than wish these limits away, Section 5 works around them: it divides the site into zones, sets moisture from field measurements and takes tree deaths from the rechecks.

![Figure 1](figures/fig1_ffe_structure.png)

*Figure 1. Storage–flux structure of FFE-FVS as applied in this study. Pools, fluxes and submodels follow the model documentation (Reinhardt & Crookston, 2003; Rebain, 2010). Dashed boxes mark what this study adds: measured moisture by zone and trees observed dead after flooding. Figure by myself and Claude, adapted from those sources.*

## 3. Data Needs

Before FFE-FVS can say anything about Zena, it needs a starting forest (trees and surface fuels), a sense of place, and weather. Two more data sets stay outside the model but locate the BDA's influence: each tree's height above the water, and stage (Table 1).

*Table 1. Inputs, formats and sources.*

| Input | FFE-FVS entry | Format, units | Zena source | Alternative |
|---|---|---|---|---|
| Site | `FVS_StandInit`: variant CI, Payette NF location code, elevation, slope, aspect, habitat type | SQLite table; ft, %, degrees | Field survey; habitat type (Steele et al., 1981) | Forest records |
| Trees | `FVS_TreeInit`: plot, tag, species, DBH, height, crown ratio, history code (live or dead), decay class 1–5, expansion factor | SQLite table or fixed-format text; in, ft, % | June 2027 census of the +1.0 m footprint and 10–15 m buffer (~0.5 ha); rechecked Sept 2027–28 | FIA plots; TreeMap (Riley et al., 2021; Houtman et al., 2025) |
| Surface fuels | `FUELINIT` (hard), `FUELSOFT` (rotten): loads by size class, litter, duff | keyword fields; tons ac⁻¹ | 10–15 planar-intersect transects (Brown, 1974; Lutes et al., 2006) | FFE defaults by cover type; LANDFIRE (Rollins, 2009) |
| Fuel moisture | `MOISTURE` (for SIMFIRE): 1-h, 10-h, 100-h, 1000-h, duff, live woody, live herb | keyword fields; % | 36 stations at 0–40 m from water | gridMET dead fuel moisture (Abatzoglou, 2013) |
| Fire weather | `SIMFIRE`: wind, temperature, season | mi h⁻¹, °F, season code | Wildfire: driest-decile station weather; prescribed burn: local prescription | FFE defaults |
| Relative elevation | not a model input; assigns each tree a zone | m above water surface | Lidar REM (Getzloff et al., 2026) for zone areas; auto level or RTK GPS at each tree | REM referenced to the NHD flowline |
| Stage | not a model input; sets footprint and zone areas | m; time series | REM footprints, +0.25 to +1.00 m; pool logger; wet-edge GPS walk | None |

**Inundation footprint.** Where will the water go? The relative elevation model (REM) detrends a 1 m lidar DEM along the NHD flowline (Olson et al., 2014). Because that datum sits about 1.1 m above the water surface near the Road cross section, heights are re-referenced to the channel traced through the REM. Each scenario floods channel-connected pixels at or below the stage rise (Figure 2; personal tinkering). The footprint grows surprisingly unevenly, sixfold from +0.50 to +1.00 m, as water spills onto the flat west of the channel. The fill is a static bathtub, valid only near the road cross section. So, the REM supplies zone areas, and surveyed elevations place each tree.

![Figure 2](figures/fig2_inundation_rem.png)

*Figure 2. Inundation footprints for stage rises of 0.25–1.00 m behind a BDA complex near the Road cross section, from a bathtub fill of the lidar REM. Areas are cumulative within the map. From Getzloff et al. (2026).*

**Initial condition.** The census hands FFE its tree list, dead trees included with history codes and decay class. Transects give fuel loads by size class, hard and rotten.

**Forcing.** Each station is a small weather post and temperature and humidity give 1-h moisture as equilibrium moisture content, sticks give 10-h, and monthly gravimetric samples give the rest. Driest-decile summer values by distance band make each zone's wildfire set, September values its prescribed-burn set, and the control transects the no-BDA versions.

**Outputs.** FFE-FVS writes SQLite tables per stand and year. Each simulated burn fills `FVS_BurnReport` (flame length, fire type), `FVS_Mortality` (basal area killed) and `FVS_Consumption` (fuel consumed by component). `FVS_Fuels`, `FVS_SnagSum` and `FVS_StrClass` hold surface fuel (tons ac⁻¹), snag density and canopy cover; R reads them via RSQLite.

**Data borrowing?** TreeMap imputes one FIA plot to each 30 m pixel (Riley et al., 2021), so the footprint spans about two pixels of mostly non-riparian plots, and gridMET's ~4 km cells cannot see a valley-bottom gradient. Kennedy et al. (2021) found fire predictions most sensitive to whether stylized fuel models or modeled loads were used, which argues for measuring.

## 4. Calibration

FFE-FVS ships with sensible variant defaults, but Zena will soon have its own say. Three groups of parameters bear on this problem (Table 2), and two checks keep the inputs honest. Flood deaths are not among them. The rechecks will record which trees die, and the model isn’t asked to predict this.

*Table 2. Parameters, targets and observations.*

| Parameter | Entry | Target variable | Observations | Prior studies |
|---|---|---|---|---|
| Snag fall rate and age when the last 5% fall | `SNAGFALL` | Fraction of snags standing by years since death | Russell et al. (2006); Stevens-Rumann et al. (2020); tagged Zena snags | Hansen et al. (2015); Kennedy et al. (2021) |
| Down wood decay and duff production | `FUELDCAY`, `DUFFPROD` | Woody fuel load by size class over time | Stevens-Rumann et al. (2020) chronosequence; re-measured Zena transects | Kennedy et al. (2021) |
| Diameter growth scaling | automatic from measured increments | Diameter increment | Cores from a census subsample | Dixon (2002) |

**Snag fall and decay.** SNAGFALL multipliers are tuned to western Idaho, where Douglas-fir snags had a predicted half-life of 12–13 years in a salvage-logged burn and 15–16 years in an unlogged burn, and ponderosa pine snags fell sooner (Russell et al., 2006). Central Idaho will test these numbers. Snag density fell after 7–9 years, but large snags still stood 24 years after fire (Stevens-Rumann et al., 2020). FUELDCAY and DUFFPROD are tuned to that study's fuel loads by years since fire. Flood-killed trees die unburned, standing in saturated soil, and nobody yet knows whether they fall and rot like fire-killed ones. The tagged Zena snags will tell us, but very slowly.

**Equifinality.** Different pairs of fall and decay rates can tell the same fuel story. Kennedy et al. (2021) found coarse fuel predictions sensitive to surface fuel decay, and to snag fall when snags were dense, as they may be if flooding kills trees. Rather than crown a single winner, I keep every parameter set within tolerance of both targets (snag density and coarse fuel load), examine the Pareto front between them, and carry the survivors into the experiment as factor D.

**Growth.** When measured diameter increments are supplied, FVS scales its large-tree diameter growth model to them automatically (Dixon, 2002). Growth governs how quickly the canopy, and with it the canopy fuel, fills in over 30 years.

**Inundation map.** The bathtub map gets a reality check as well. At each observed stage, the GPS-walked wet edge tests the REM footprint, scored as the overlap between mapped and observed flooded area. A poor match would call for a hydraulic model before trees are zoned.

**Checks on the fire submodel.** There is no observed fire to calibrate against, and nobody is hoping for one; USFS will implement one at some point, but the timeline is unknown. Instead, FFE's selected fuel models and computed canopy base height are compared with the measured fuelbeds and crown bases. Logger-derived 1-h and 10-h moistures are compared with gravimetric samples, using bias and RMSE. If managers light a prescribed burn near Zena, its measured flame lengths and fuel consumption would be the first direct test.

## 5. Numerical Experiment Design

**Hypotheses.** Currently, I have two central questions: does wetting the corridor tame wildfire, and what does it do to prescribed fire?

- **H1 (wetting tames wildfire).** Under wildfire weather, simulated flame length and basal area killed in the flooded and fringe zones fall well below the no-BDA counterfactual, and the difference fades with distance from the water.
- **H2 (a narrower burn window).** Under prescribed-burn weather, the same wetting leaves fuels near the pools too moist to burn well, so flame length and fuel consumption there drop toward zero. Wetting that shields the corridor from wildfire would also make it harder to treat with fire.
- **H3 (late-arriving fuel).** Trees that die after flooding reach the ground over the following decade or two. Post-fire surface fuels in central Idaho peaked 14–20 years after fire (Stevens-Rumann et al., 2020), and beetle-killed ponderosa pine snags took a median 9–12 years to fall (Hansen et al., 2015). So the wildfire advantage of wetting should narrow in the 10- and 20-year burns, most where the pool has drawn down. If no trees die, the same runs show how much fuel the corridor gathers on its own.

**Spatial units.** Each tagged tree is assigned to a zone by its height $z$ above the full-pool water surface. Z1 is flooded ($z < 0$), Z2 is the fringe ($0 \le z < 0.5$ m) and Z3 is the rest of the census buffer. Each zone runs as its own FVS stand with its own moisture, and results are weighted by zone areas from the REM. Because stage enters only through those areas, the area-weighted results can be recomputed for every mapped stage, +0.25 to +1.00 m (Figure 2), without new runs, assuming the moisture gradient moves with the water's edge. The footprint's sixfold jump between +0.50 and +1.00 m makes that worth doing.

**Factors.** The factors are crossed as in Table 3.

*Table 3. Experimental factors.*

| Factor | Levels | How it is imposed |
|---|---|---|
| A. Water | no BDA (June census, control moisture); BDA at full pool (Z1 cannot burn); BDA drawn down (Z1 burns at water's-edge moisture) | Tree list, rechecked for the BDA levels; `MOISTURE` by zone |
| B. Fire type | wildfire (driest-decile weather, summer); prescribed burn (prescription weather, fall) | `SIMFIRE` wind, temperature and season; matching `MOISTURE` set |
| C. Burn year | 0, 10, 20, 30 | Separate projection for each burn year |
| D. Snag and decay parameters | CI defaults; calibrated sets | `SNAGFALL`, `SNAGDCAY`, `FUELDCAY` |

Each burn year has its own projection, so an earlier simulated fire never alters the stand a later one encounters. Moisture in FFE shapes only the burn, not fuel dynamics, so the wet and control runs at each burn year also bracket what happens if wetting lasts or lapses. That gives 3 × 2 × 4 × 2 = 48 scenarios across three zone stands, about 130 stand runs once the unburnable full-pool Z1 runs drop out. A fixed random-number seed (RANNSEED) makes every run repeatable. The whole set takes minutes. An R script writes the tree lists and keyword files, projects 2027–2057 in 5-year cycles with annual fuel reports and reads the output.

**Responses and analysis.** Each burn reports flame length and fire type (`FVS_BurnReport`), basal area killed (`FVS_Mortality`) and fuel consumed by component (`FVS_Consumption`). Surface fuel and snag density just before each burn come from `FVS_Fuels` and `FVS_SnagSum`, and canopy cover from `FVS_StrClass`. Each response is compared with the counterfactual, $\Delta Y = Y_{\mathrm{BDA}} - Y_{\mathrm{noBDA}}$, by zone, fire type and burn year, then area-weighted.

- **H1** holds if, in the year-0 wildfire, Δ flame length and Δ basal area killed are negative in Z1 and Z2 and smaller in Z3.
- **H2** holds if, in the year-0 prescribed burn, the wetted Z1 and Z2 consume little fuel while the counterfactual burns as prescribed.
- **H3** is tested by how the wildfire Δ shifts from the year-0 to the year-30 burn, with a factorial ANOVA partitioning its variance among water level, burn year and the snag and decay parameters.

**Rationale/extension of prior work.** Fairfax and Whittle (2020) and Fairfax et al. (2024) measured greenness and burn severity of established beaver complexes during wildfire. They did not follow the fuels that wetting creates or ask what wetting does to prescribed fire. Hansen et al. (2015) followed fuels after widespread tree death, but in dry upland pine where wetting played no part. Van de Water and North (2011) applied FFE-FVS to riparian fuels but compared existing and reconstructed stands rather than projecting a disturbance. Through measured moisture and measured trees, on one census, under both kinds of fire a manager might face, for three decades, the prior studies can be joined. The drawn-down level stands in for a pool that drops in late summer or after a dam is abandoned (Larsen et al., 2021). The design also treats the parameter uncertainty Kennedy et al. (2021) identified as a factor. From the management side, there’s lots of talk about riparian fire. I’ve heard various iterations of the following question dozens of times since August: if we wet this corridor, what happens when fire comes, whether we light it or not?

**Link to stream temperature.** Cover and height by zone, before and after each burn, set riparian shade in a stream temperature model such as Heat Source (Boyd & Kasper, 2003). These runs will supply the canopy scenarios for my dissertation's stream temperature chapter.

**Limits.** Zones assume trees at equal height above the water share conditions, and moisture is fixed within each burn. FFE's decay rates do not respond to moisture, which the calibrated decay sets in factor D only partly cover. Willow and other shrub response is outside FFE. FFE predicts no flood deaths, so H3's fuel pulse is only as large as the deaths the rechecks find. Results are relative comparisons among scenarios, not forecasts of a particular fire. For a question about how fire would behave in a wetted corridor, the comparison is useful.

## References

Abatzoglou, J. T. (2013). Development of gridded surface meteorological data for ecological applications and modelling. *International Journal of Climatology*, *33*(1), 121–131. https://doi.org/10.1002/joc.3413

Boyd, M., & Kasper, B. (2003). *Analytical methods for dynamic open channel heat and mass transfer: Methodology for Heat Source model version 7.0*. Oregon Department of Environmental Quality.

Brown, J. K. (1974). *Handbook for inventorying downed woody material* (General Technical Report INT-16). USDA Forest Service, Intermountain Forest and Range Experiment Station.

Crookston, N. L., & Dixon, G. E. (2005). The forest vegetation simulator: A review of its structure, content, and applications. *Computers and Electronics in Agriculture*, *49*(1), 60–80. https://doi.org/10.1016/j.compag.2005.02.003

Dixon, G. E. (Comp.). (2002, revised frequently). *Essential FVS: A user's guide to the Forest Vegetation Simulator* (Internal Report). USDA Forest Service, Forest Management Service Center.

Dunham, J. B., Rosenberger, A. E., Luce, C. H., & Rieman, B. E. (2007). Influences of wildfire and channel reorganization on spatial and temporal variation in stream temperature and the distribution of fish and amphibians. *Ecosystems*, *10*(2), 335–346. https://doi.org/10.1007/s10021-007-9029-8

Dwire, K. A., & Kauffman, J. B. (2003). Fire and riparian ecosystems in landscapes of the western USA. *Forest Ecology and Management*, *178*(1–2), 61–74. https://doi.org/10.1016/S0378-1127(03)00053-7

Fairfax, E., & Whittle, A. (2020). Smokey the Beaver: Beaver-dammed riparian corridors stay green during wildfire throughout the western United States. *Ecological Applications*, *30*(8), e02225. https://doi.org/10.1002/eap.2225

Fairfax, E., Whipple, A., Wheaton, J. M., Osorio, B., Miller, J., Kirksey, K., Perez, N., Gilbert, J. T., & Jordan, C. E. (2024). Impacts of beaver dams on riverscape burn severity during megafires in the Rocky Mountain region, western United States. In J. L. Florsheim, A. P. O'Dowd, & A. Chin (Eds.), *Biogeomorphic responses to wildfire in fluvial ecosystems* (Special Paper 562, pp. 131–151). Geological Society of America. https://doi.org/10.1130/2024.2562(07)

FVS Staff. (2008, revised frequently). *Central Idaho (CI) variant overview—Forest Vegetation Simulator* (Internal Report). USDA Forest Service, Forest Management Service Center.

Getzloff, L., et al. (2026). *Fire Fuel or Salmonid Shade? A Co-Management Approach to Evaluating Tradeoffs Between Wetland Canopy Cover and Conifer Fuel Connectivity* (Paper No. 36-1) [Poster]. Geological Society of America Annual Meeting.

Hansen, E. M., Johnson, M. C., Bentz, B. J., Vandygriff, J. C., & Munson, A. S. (2015). Fuel loads and simulated fire behavior in "old-stage" beetle-infested ponderosa pine of the Colorado Plateau. *Forest Science*, *61*(4), 644–664. https://doi.org/10.5849/forsci.14-081

Houtman, R. M., Leatherman, L. S. T., Zimmer, S. N., Housman, I. W., Shrestha, A., Shaw, J. D., & Riley, K. L. (2025). *TreeMap 2022 CONUS: A tree-level model of the forests of the conterminous United States circa 2022* [Dataset]. Forest Service Research Data Archive. https://doi.org/10.2737/RDS-2025-0032

Johnson, M. C., Kennedy, M. C., Harrison, S. C., Churchill, D., Pass, J., & Fischer, P. W. (2020). Effects of post-fire management on dead woody fuel dynamics and stand structure in a severely burned mixed-conifer forest, in northeastern Washington State, USA. *Forest Ecology and Management*, *470–471*, 118190. https://doi.org/10.1016/j.foreco.2020.118190

Kennedy, M. C., Johnson, M. C., & Harrison, S. C. (2021). Model predictions of postwildfire woody fuel succession and fire behavior are sensitive to fuel dynamics parameters. *Forest Science*, *67*(1), 30–42. https://doi.org/10.1093/forsci/fxaa036

Kozlowski, T. T. (1997). Responses of woody plants to flooding and salinity. *Tree Physiology*, *17*(7), 490 (Tree Physiology Monograph No. 1). https://doi.org/10.1093/treephys/17.7.490

Larsen, A., Larsen, J. R., & Lane, S. N. (2021). Dam builders and their works: Beaver influences on the structure and function of river corridor hydrology, geomorphology, biogeochemistry and ecosystems. *Earth-Science Reviews*, *218*, 103623. https://doi.org/10.1016/j.earscirev.2021.103623

Lutes, D. C., Keane, R. E., Caratti, J. F., Key, C. H., Benson, N. C., Sutherland, S., & Gangi, L. J. (2006). *FIREMON: Fire effects monitoring and inventory system* (General Technical Report RMRS-GTR-164-CD). USDA Forest Service, Rocky Mountain Research Station.

McCaughey, W. W., & Weaver, T. (1991). Seedling submergence tolerance of four western conifers. *Tree Planters' Notes*, *42*(2), 45–48.

Olson, P. L., Legg, N. T., Abbe, T. B., Reinhart, M. A., & Radloff, J. K. (2014). *A methodology for delineating planning-level channel migration zones* (Publication No. 14-06-025). Washington State Department of Ecology.

Parks, S. A., & Abatzoglou, J. T. (2020). Warmer and drier fire seasons contribute to increases in area burned at high severity in western US forests from 1985 to 2017. *Geophysical Research Letters*, *47*(22), e2020GL089858. https://doi.org/10.1029/2020GL089858

Pierce, J., Sadegh, M., Walser, C., Lenhart, S., Bergstrom, A., Iskin, E., Huber, D., & Bouwes, B. (2025). From Flames to Fish: Co-management for wildfire and aquatic species at Zena Creek Ranch, Idaho [Poster]. Geological Society of America Rocky Mountain Section 75th Annual Meeting. https://doi.org/10.1130/abs/2025RM-410461

Pollock, M. M., Beechie, T. J., Wheaton, J. M., Jordan, C. E., Bouwes, N., Weber, N., & Volk, C. (2014). Using beaver dams to restore incised stream ecosystems. *BioScience*, *64*(4), 279–290. https://doi.org/10.1093/biosci/biu036

Rebain, S. A. (Comp.). (2010, revised frequently). *The Fire and Fuels Extension to the Forest Vegetation Simulator: Updated model documentation* (Internal Report). USDA Forest Service, Forest Management Service Center.

Reinhardt, E., & Crookston, N. L. (Tech. Eds.). (2003). *The Fire and Fuels Extension to the Forest Vegetation Simulator* (General Technical Report RMRS-GTR-116). USDA Forest Service, Rocky Mountain Research Station.

Reinhardt, E. D., Keane, R. E., & Brown, J. K. (1997). *First Order Fire Effects Model: FOFEM 4.0, user's guide* (General Technical Report INT-GTR-344). USDA Forest Service, Intermountain Research Station.

Riley, K. L., Grenfell, I. C., Finney, M. A., & Wiener, J. M. (2021). TreeMap, a tree-level model of conterminous US forests circa 2014 produced by imputation of FIA plot data. *Scientific Data*, *8*, 11. https://doi.org/10.1038/s41597-020-00782-x

Rollins, M. G. (2009). LANDFIRE: A nationally consistent vegetation, wildland fire, and fuel assessment. *International Journal of Wildland Fire*, *18*(3), 235–249. https://doi.org/10.1071/WF08088

Rothermel, R. C. (1972). *A mathematical model for predicting fire spread in wildland fuels* (Research Paper INT-115). USDA Forest Service, Intermountain Forest and Range Experiment Station.

Russell, R. E., Saab, V. A., Dudley, J. G., & Rotella, J. J. (2006). Snag longevity in relation to wildfire and postfire salvage logging. *Forest Ecology and Management*, *232*(1–3), 179–187. https://doi.org/10.1016/j.foreco.2006.05.068

Scott, J. H., & Reinhardt, E. D. (2001). *Assessing crown fire potential by linking models of surface and crown fire behavior* (Research Paper RMRS-RP-29). USDA Forest Service, Rocky Mountain Research Station.

Steele, R., Pfister, R. D., Ryker, R. A., & Kittams, J. A. (1981). *Forest habitat types of central Idaho* (General Technical Report INT-114). USDA Forest Service, Intermountain Forest and Range Experiment Station.

Stevens-Rumann, C. S., Hudak, A. T., Morgan, P., Arnold, A., & Strand, E. K. (2020). Fuel dynamics following wildfire in US Northern Rockies forests. *Frontiers in Forests and Global Change*, *3*, 51. https://doi.org/10.3389/ffgc.2020.00051

USDA Forest Service. (2026). *ForestVegetationSimulator* [Software]. GitHub. https://github.com/USDAForestService/ForestVegetationSimulator

Van de Water, K., & North, M. (2011). Stand structure, fuel loads, and fire behavior in riparian and upland forests, Sierra Nevada Mountains, USA; a comparison of current and reconstructed conditions. *Forest Ecology and Management*, *262*(2), 215–228.

Van Wagner, C. E. (1977). Conditions for the start and spread of crown fire. *Canadian Journal of Forest Research*, *7*(1), 23–34. https://doi.org/10.1139/x77-004

Wheaton, J. M., Bennett, S. N., Bouwes, N., Maestas, J. D., & Shahverdian, S. M. (Eds.). (2019). *Low-tech process-based restoration of riverscapes: Design manual* (Version 1.0). Utah State University Restoration Consortium.

Whitlow, T. H., & Harris, R. W. (1979). *Flood tolerance in plants: A state-of-the-art review* (Technical Report E-79-2). U.S. Army Engineer Waterways Experiment Station, Environmental Laboratory.
