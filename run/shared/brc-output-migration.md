# White-carbon output migration

See the [BrC implementation guide](brc-implementation.md) for the species, physics and validation cases.

| Legacy output | Replacement | Units |
| --- | --- | --- |
| SpeciesConc_WTC, SpeciesRst_WTC, SpeciesBC_WTC, SPC_WTC | Request the corresponding PWTC and SWTC fields separately | mol mol⁻¹ dry air |
| AODHyg* cross section or column optical depth tagged WTC | Same diagnostic tagged WhiteCarbon | Dimensionless optical depth |
| BrCAAOD* tagged WTC | Same diagnostic tagged WHITECARBON | Dimensionless absorption optical depth |
| RadAOD* and related RRTMG diagnostics tagged WTC | Same diagnostic tagged WHTC, the combined white aerosol mask | Units depend on the RRTMG diagnostic |
| BrCWhiteMass | Same field, the primary plus secondary white aerosol on a carbon-equivalent basis | kg C equivalent per grid box |

The shared bin uses the sum of dry organic matter concentrations for PWTC
and SWTC. Species mole mixing ratios are distinct quantities and cannot
be added to recover that optical input once the molecular weights differ.
A legacy checkpoint must contain both component fields. A checkpoint
containing only WTC provides no unique split.

| Legacy transfer | Replacement | Amount per chemistry step per grid box |
| --- | --- | --- |
| BrCFluxFSOAP2FSOAS | BrCFluxFSOAP2FSOAS | kg OM |
| BrCFluxFSOAS2BRC | BrCFluxFSOAS2BRCSOA | kg OM |
| BrCFluxBRC2WTC | BrCFluxBRCSOA2SWTC | kg OM |
| BrCFluxNPBRC2WTC | BrCFluxNPBRCPOA2PWTC | kg C |

## Converting a restart from before the secondary organic-matter change

Use Python 3.11 or newer with NetCDF's `ncdump` and NCO's `ncks` and
`ncap2` available. Pass a new destination path.

```sh
python3 run/shared/migrate_brc_restart.py legacy_restart.nc4 secondary_om_restart.nc4
```

The converter reads the declared units and supports the Classic
`SpeciesRst_` and GCHP `SPC_` field prefixes. It scales BRCSOA and SWTC
by 0.14412 for dry mole mixing ratios or 1.8 for mass-based values,
preserves PWTC, and removes the retired WTC field. It writes a JSON
receipt with both file checksums and adds the `secondary-om-v1` schema
marker. Update the case to use the converted chemistry restart and keep
its matching HEMCO restart where applicable. Run the converter only on a
checkpoint written on the legacy carbon basis. New model checkpoints
already use the secondary organic-matter basis.
