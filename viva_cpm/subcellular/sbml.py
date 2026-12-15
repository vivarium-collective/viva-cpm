from process_bigraph import Process
from viva_tellurium.processes import TelluriumProcess


class SBMLSubcell(Process):
    """Per-cell SBML ODE via viva-tellurium. The environmental ligand is pushed
    into a held floating species each step; a chosen species is published as
    the cell's scalar ``state`` (e.g. stemness)."""

    config_schema = {
        "model": {"_type": "string", "_default": ""},
        "ligand_species": {"_type": "string", "_default": "Wnt"},
        "state_species": {"_type": "string", "_default": "S"},
        "ligand_scale": {"_type": "float", "_default": 1.0},
    }

    def initialize(self, config):
        self.ligand_species = config["ligand_species"]
        self.state_species = config["state_species"]
        self.scale = float(config["ligand_scale"])
        # bulk_species=False: this process reads/writes species by NAME (dict), not
        # the bulk Array leaf that is TelluriumProcess's post-#26 default.
        self._tp = TelluriumProcess(
            {"model": config["model"], "bulk_species": False}, core=self.core)

    def inputs(self):
        return {"ligand": "float"}

    def outputs(self):
        return {"state": "overwrite[float]"}

    def update(self, inputs, interval):
        ligand = float((inputs or {}).get("ligand", 0.0)) * self.scale
        out = self._tp.update({"species": {self.ligand_species: ligand}}, interval)
        return {"state": float(out["species"][self.state_species])}
