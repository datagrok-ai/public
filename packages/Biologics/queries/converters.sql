--name: biologicsDrugIdToSmiles
--friendlyName: Converters | Biologics Drug to SMILES
--description: "Retrieve the SMILES of a biologics drug (a small molecule) given its identifier that follows the pattern GROKMOL-######. As a converter it turns the identifier into the molecule wherever one is typed for a molecule, such as the molecule field of a sketcher."
--meta.role: converter
--meta.inputRegexp: (GROKMOL-[0-9]+)
--connection: Biologics:biologics
--input: string drugIdentifier = "GROKMOL-000001"
--output: string smiles {semType: Molecule}
SELECT smiles
FROM biologics.drugs
WHERE identifier = @drugIdentifier
limit 1;
-- end
