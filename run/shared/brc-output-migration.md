# White-carbon output migration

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
