"""
Library of classes defining how population of agent cells evolve during the simulation.
Each class must contain the following methods:
'update' defines how the population evolves at each time step.
'record' defines which paramters are recorded.
"""

"""External libaries"""
import numpy as np

rng = np.random.default_rng()


def set_seed(seed):
    """Reset the module RNG with a deterministic seed."""
    global rng
    rng = np.random.default_rng(seed)


class LineageRecords:

    def __init__(self, CellNumber, SampleNumber, SampleInterval):
        self.SampleInterval = SampleInterval
        self.Time = np.zeros(SampleNumber)
        self.Iterator = 0

    def reset(self, SampleNumber):
        self.Time = np.zeros(SampleNumber)
        self.Iterator = 0


class SimpleEvolution:

    def __init__(self, CellNumber, SampleNumber, SampleInterval, Override=None):
        self.CellNumber = CellNumber
        self.Records = LineageRecords(CellNumber, SampleNumber, SampleInterval)
        self.BirthIndices = None
        self.DeathIndices = None
        self.HasMutated = False
        self.SdCheY = 0.5
        self.SdReceptorMethylationRate = 0.25
        # self.RespawnPosition = 0.25
        if Override is not None:
            print('Overriding parameters in Lineages!')
            self.override_parameters(Override)

    def update(self, CellBody, CellMind, World):
        self.update_birth_death(CellBody, World)
        if self.BirthIndices.size > 0:
            self.evolve_population(CellMind, CellBody, World)

    def record(self, Clock):
        self.Records.Time[self.Records.Iterator] = Clock
        self.Records.Iterator += 1

    def update_birth_death(self, CellBody, World):
        # Winners = CellBody.Position[:,0] > (World.Dimensions[0] - 50)
        DividingCells = CellBody.CellSize > CellBody.CellMaximunSize
        # self.BirthIndices = np.nonzero(np.logical_or(Winners, DividingCells))[0]
        self.BirthIndices = np.nonzero(DividingCells)[0]
        # Losers = CellBody.Position[:,0] < 50
        pole_age = CellBody.CellPoleAge
        DyingCells = np.maximum(pole_age[:, 0], pole_age[:, 1]) > CellBody.CellPoleMaximumAge
        # self.DeathIndices = np.nonzero(np.logical_or(Losers, DyingCells))[0]
        self.DeathIndices = np.nonzero(DyingCells)[0]
        Difference = len(self.BirthIndices) - len(self.DeathIndices)
        if Difference > 0:
            available = np.ones(CellBody.CellNumber, dtype=bool)
            available[self.BirthIndices] = False
            available[self.DeathIndices] = False
            pool = np.nonzero(available)[0]
            if pool.size >= Difference:
                extra = rng.choice(pool, size=Difference, replace=False)
            else:
                extra = rng.integers(0, CellBody.CellNumber, Difference)
            self.DeathIndices = np.concatenate([self.DeathIndices, extra])
        elif Difference < 0:
            self.BirthIndices = np.concatenate([self.BirthIndices, rng.integers(0, CellBody.CellNumber, -Difference)])

    def evolve_population(self, CellMind, CellBody, World):
        birth_idx = self.BirthIndices
        death_idx = self.DeathIndices
        n_events = len(birth_idx)
        # CellBody.Position[birth_idx, 0] = World.Dimensions[0] * self.RespawnPosition
        # CellBody.Position[death_idx, 0] = World.Dimensions[0] * self.RespawnPosition
        CellBody.Position[death_idx, :] = CellBody.Position[birth_idx, :]
        CellBody.QuaternionOrientation[death_idx, :] = CellBody.QuaternionOrientation[birth_idx, :]
        CellBody.OrientationXYZ[death_idx, :] = CellBody.OrientationXYZ[birth_idx, :]
        CellMind.Methylation[death_idx, :] = CellMind.Methylation[birth_idx, :]
        CellMind.CheY[death_idx] = CellMind.CheY[birth_idx] + (rng.random(n_events) - 0.5) * self.SdCheY
        np.clip(CellMind.CheY, 1e-12, None, out=CellMind.CheY)
        CellMind.ReceptorMethylationRate[death_idx, :] = CellMind.ReceptorMethylationRate[birth_idx, :] * np.exp(
            (rng.random((n_events, CellMind.ReceptorNumber)) - 0.5) * self.SdReceptorMethylationRate
        )
        np.clip(CellMind.ReceptorMethylationRate, 0.0, None, out=CellMind.ReceptorMethylationRate)
        if hasattr(CellMind, 'ClusterRelativeActivityEquilibrium'):
            eq = CellMind.ClusterRelativeActivityEquilibrium[None, :]
            CellMind.ReceptorDemethylationRate[death_idx, :] = (
                CellMind.ReceptorMethylationRate[death_idx, :]
                * (1.0 - eq)
                / (eq * (eq * (CellMind.DemethylationActivationFactor - 1.0) + 1.0))
            )
        CellBody.CellPoleAge[death_idx, :] = CellBody.CellPoleAge[birth_idx, :]
        CellBody.CellPoleAge[death_idx, 0] = 0
        CellBody.CellPoleAge[birth_idx, 1] = 0
        CellBody.LigandConsumedIntegrated[birth_idx, :] = 0
        CellBody.LigandConsumedIntegrated[death_idx, :] = 0
        CellBody.CellSize[birth_idx] = 1
        CellBody.CellSize[death_idx] = 1
        self.HasMutated = True

    def override_parameters(self, Override):
        for item in vars(Override):
            assert hasattr(self, item)
            setattr(self, item, getattr(Override, item))


class NoEvolution:

    def __init__(self, CellNumber, SampleNumber, SampleInterval, Override=None):
        self.Records = LineageRecords(CellNumber, SampleNumber, SampleInterval)

    def update(self, CellBody, CellMind, World):
        pass

    def record(self, Clock):
        self.Records.Time[self.Records.Iterator] = Clock
        self.Records.Iterator += 1
