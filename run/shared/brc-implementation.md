# Brown carbon in GEOS-Chem 14.8.1

## Configuration and species

GCClassic and GCHP read `aerosols.carbon.brown_carbon` from
`geoschem_config.yml`. An enabled run needs FSOAS, BRCSOA, PWTC and
SWTC. FSOAP and NPBRCPOA are optional chemistry sources. The fire
inventory options that produce BrC tracers require brown carbon to
be enabled. Select the intended inventory and injection profile in
HEMCO. For GCHP, also verify that ExtData supplies the corresponding
imports. The staged FINN MODIS+VIIRS and GFAS profiles are Euler
qualification inputs.

| Pathway | Transport basis | Transfer |
| --- | --- | --- |
| FSOAP → FSOAS | Organic matter, 150 g/mol | Condensation with a configurable lifetime, one day by default |
| FSOAS → BRCSOA | Organic matter, 150 g/mol | First-order darkening. The loss of FSOAS is added to BRCSOA before bleaching |
| BRCSOA → SWTC | Organic matter, 150 g/mol | First-order secondary bleaching, integrated over the chemistry timestep |
| NPBRCPOA → PWTC | Carbon, 12.01 g/mol | First-order primary bleaching |
| PBRCPOA and DBRCPOA | Carbon, 12.01 g/mol | Persistent and directly emitted optically dark primary aerosol |

The chemistry operators transfer kilograms per grid box per chemistry
step. For example, if 1.8 kg OM darkens and one quarter of the resulting
stock bleaches in the same step, 1.35 kg OM stays in BRCSOA and 0.45 kg
OM moves into SWTC. The factor 1.8 is used to interpret older carbon-basis
checkpoints and to express secondary tracers as carbon equivalents in
family diagnostics. The current chemistry transfers OM directly.

Bleaching scheme 0 sets both bleaching rates to zero while allowing
condensation and darkening. Schemes 1 and 2 use a one-day lifetime, with
scheme 2 restricted to boxes whose top is within 1 km above ground.
Schemes 3 and 4 use the Schnitzler viscosity-dependent lifetime with
fixed and local ozone, respectively. If local ozone is unavailable,
scheme 4 uses the fixed partial pressure. Species IDs and scratch arrays
are prepared when the chemistry first runs. Cleanup releases those
arrays so the next initialization can use a different grid.

FOCPO ages to FOCPI through the shared hydrophobic-to-hydrophilic
operator. Both stay separate from fossil OC during transport and aging.

## Aerosol optics and diagnostics

Primary carbon is converted to dry organic concentration using the
local OC-to-OM factor. Secondary BRCSOA and SWTC are already in organic
mass and are divided by grid-box air volume. PWTC and SWTC remain
separate in concentration output. Their dry organic concentrations
are added at shared optical bin 8. GCHP Cloud-J applies the same
hygroscopic growth and extinction factor to both terms of that sum.

FSOAS has a separate mass and diagnostic slot and uses the organic
aerosol optics table. Its mass is separate from the ordinary OCPI+SOA
pool and the BRCSOA pool. DBRCPOA goes through dry optical slot 3 and
contributes to DBRCPOA-tagged output with the dry optical coefficients
at every ambient RH. Its hygroscopic registry entry makes the diagnostic
tag available. It does not add a wet aerosol contribution.

The aerosol mapping validates active species against fixed table
slots. A new carrier requires a table slot and its routing to be
defined. The Cloud-J mapping selects Cloud-J optical records separately
from the online aerosol tables. The ordinary organic records are used
for the standard qualification. Additional BrC optical records require
a suitable input table and separate validation.

AOD and absorption AOD are dimensionless. Configure wavelengths in the
run YAML and use the wavelength placeholders in the History file.
Classic qualification covers 350, 440 and 550 nm. Chemistry transfer
fields are amounts per chemistry step. A time-averaged transfer field
must be multiplied by the number of sampled chemistry steps to obtain
the amount transferred over an interval. Family diagnostics combine
primary and secondary stocks on a carbon-equivalent basis. BrCAbsMass
includes FSOAS, BRCSOA, NPBRCPOA, PBRCPOA and DBRCPOA. BrCTotMass also
includes PWTC and SWTC. These are mass fields in kg C per grid box.
The BrC absorption AOD fields measure the optical effect. See the
[output and restart migration guide](brc-output-migration.md) for
field names, units and the checkpoint converter.

## Validation and control runs

For a restart test, compare a continuous six-hour case with a case
resumed from its three-hour checkpoint. Use both Classic restart streams
with their matching timestamps. Compare the decoded calendar times and
fields, and confirm that only the physical white tracers are present.
For GCHP 14.8.1, set `SCALE_TRACERS_BY_RESTART_DELP_DRY: 1` in existing
case configurations when matching the earlier pressure-scaling
behavior. The 14.8.1 template already sets it.

For the Euler FIREX comparison, use the June 8, 2019 00 UTC checkpoints,
global MERRA-2 at 2° × 2.5° with 47 levels in Classic or C48 with 72 levels
in GCHP. Use 600 s transport and 1200 s chemistry. The primary validation
runs for 49 hours with FINN MODIS+VIIRS and staged GFAS injection.
For a prolonged run, control diagnostic cadence and compare against an
otherwise matched reference. Retain actual FSOAP flux, dry-air mass,
process budgets, aerosol extinction and absorption, and the active
photolysis output. Verify the driver-specific DBRCPOA wet deposition
settings before comparing budgets across drivers.

Keep science and runtime comparisons distinct. Use stock 14.8.1 and
the BrC build with BrC off to estimate residual integration overhead.
Use the same BrC build off and on to estimate the cost of active
tracers, chemistry and optics. Keep common forcing, placement, binding,
output fields and sampling cadence fixed across each comparison.
Repeat matched allocations and vary order to limit timing noise.
