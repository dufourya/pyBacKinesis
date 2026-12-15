"""
Library of classes defining environments for agent-based simulations.
Each class must contain the following methods:
'update' defines how the world evolves at each time step.
'record' defines which paramters are recorded.
'get_ligand_concentration' communicates ligand concentrations with the CellBody class.
'initialize_cell_positions' defines how cells are seeded into the world.
'check_world_boundaries' determines the physical interactions between cells and ophysical obstacles or boundaries.
"""

"""External libaries"""
import numpy as np
from scipy import ndimage

rng = np.random.default_rng()


class WorldRecords:
    """Stores chemical concentrations over time.

    For static 1D worlds (mode='static_x') and spatially uniform worlds
    (mode='uniform_t'), stores only the non-redundant dimensions and exposes
    `LigandConcentration` as a zero-copy broadcast view to avoid multi-GB
    allocations and pickle files.
    """

    def __init__(self, World, SampleNumber, SampleInterval, mode='full'):
        self.SampleInterval = SampleInterval
        self.Time = np.zeros(SampleNumber)
        self.Iterator = 0
        self._mode = mode
        self._X = int(World.DimensionsScaled[0])
        self._Y = int(World.DimensionsScaled[1])
        self._L = int(World.LigandNumber)
        if mode == 'full':
            self.LigandConcentration = np.zeros(
                (self._X, self._Y, self._L, SampleNumber), dtype=np.float32
            )
        elif mode == 'static_x':
            self._LigandProfile = np.zeros((self._X, self._L), dtype=np.float64)
            self._profile_recorded = False
        elif mode == 'uniform_t':
            self._LigandTimeSeries = np.zeros((1, 1, self._L, SampleNumber), dtype=np.float64)
        else:
            raise ValueError(f"Unknown WorldRecords mode: {mode}")

    @property
    def LigandConcentration(self):
        mode = getattr(self, '_mode', 'full')
        if mode == 'static_x':
            return np.broadcast_to(
                self._LigandProfile[:, None, :, None],
                (self._X, self._Y, self._L, len(self.Time)),
            )
        if mode == 'uniform_t':
            return np.broadcast_to(
                self._LigandTimeSeries,
                (self._X, self._Y, self._L, len(self.Time)),
            )
        if '_full_ligand_concentration' in self.__dict__:
            return self._full_ligand_concentration
        return self.__dict__['LigandConcentration']

    @LigandConcentration.setter
    def LigandConcentration(self, value):
        self._full_ligand_concentration = value

    def reset(self, SampleNumber):
        self.Time = np.zeros(SampleNumber)
        self.Iterator = 0
        if self._mode == 'full':
            shape = self._full_ligand_concentration.shape[:-1] + (SampleNumber,)
            self._full_ligand_concentration = np.zeros(shape, dtype=self._full_ligand_concentration.dtype)
        elif self._mode == 'uniform_t':
            self._LigandTimeSeries = np.zeros((1, 1, self._L, SampleNumber), dtype=np.float64)


class _BaseWorld:
    """Shared dimension handling, seeding, and boundary-reflection logic."""

    def _set_dimensions(self, dimensions, world_scaling):
        self.Dimensions = np.asarray(dimensions, dtype=np.int64)
        self._dims_float = self.Dimensions.astype(np.float64)
        self.WorldScaling = world_scaling
        self.DimensionsScaled = np.uint16(self.Dimensions / self.WorldScaling)

    def check_world_boundaries(self, CellBody):
        pos = CellBody.Position
        dims = self._dims_float
        over = pos > dims
        under = pos < 0.0
        has_over = bool(over.any())
        has_under = bool(under.any())
        if has_over or has_under:
            CellBody.Collision = np.any(over | under, axis=1)
            if has_over:
                dims_full = np.broadcast_to(dims, pos.shape)
                pos[over] = 2.0 * dims_full[over] - pos[over]
            if has_under:
                pos[under] = -pos[under]
        else:
            CellBody.Collision.fill(False)

    def initialize_cell_positions(self, CellBody):
        CellBody.Position = CellBody.Position * self._dims_float * rng.random((CellBody.CellNumber, 3))


class _MazeMixin:
    """Shared obstacle generation and obstacle collision resolution for maze worlds."""

    def _init_obstacles(self, shape_type='u', u_thickness=3, u_number_scaled=True):
        self.Obstacles = np.zeros(self.DimensionsScaled[:-1], dtype=bool)
        self.ObstaclesIndices = np.zeros(
            ((np.ndim(self.Obstacles),) + self.Obstacles.shape), dtype=np.int32
        )
        self.ObstaclesDensity = 0.2
        self.ObstaclesSize = 100
        self._u_thickness = u_thickness
        self._u_number_scaled = u_number_scaled
        if shape_type == 'u':
            self.initialize_u_shape_positions()
        elif shape_type == 'circle':
            self.initialize_circle_positions()
        elif shape_type == 'square':
            self.initialize_square_positions()
        elif shape_type == 'cross':
            self.initialize_cross_shape_positions()
        self._cache_obstacle_indices()

    def _cache_obstacle_indices(self):
        self._obs_x, self._obs_y = np.nonzero(self.Obstacles)
        self._obs_src_x = self.ObstaclesIndices[0, self._obs_x, self._obs_y]
        self._obs_src_y = self.ObstaclesIndices[1, self._obs_x, self._obs_y]

    def _resolve_obstacle_collisions(self, CellBody):
        scaled = np.uint16(CellBody.Position / self.WorldScaling)
        np.minimum(scaled, self.DimensionsScaled - 1, out=scaled)
        CellBody.PositionScaledWorld = scaled
        collisions = self.Obstacles[scaled[:, 0], scaled[:, 1]]
        if collisions.any():
            col_scaled = scaled[collisions, :2]
            obs_idx = self.ObstaclesIndices[:, col_scaled[:, 0], col_scaled[:, 1]].T
            delta = self.WorldScaling * 0.5 - np.abs(
                CellBody.Position[collisions, :2] - (0.5 + col_scaled) * self.WorldScaling
            )
            CellBody.Position[collisions, :2] -= (col_scaled - obs_idx) * delta
            CellBody.Collision = np.logical_or(CellBody.Collision, collisions)

    def initialize_circle_positions(self):
        number = np.uint16(
            self.ObstaclesDensity * self.DimensionsScaled[0] * self.DimensionsScaled[1]
            / (np.pi * (self.ObstaclesSize / 2 / self.WorldScaling) ** 2)
        )
        self.Obstacles[
            np.unravel_index(rng.integers(self.Obstacles.size, size=number), self.Obstacles.shape)
        ] = True
        distances = ndimage.distance_transform_edt(~self.Obstacles)
        self.Obstacles = distances < self.ObstaclesSize / self.WorldScaling / 2
        ndimage.distance_transform_edt(self.Obstacles, return_indices=True, indices=self.ObstaclesIndices)
        self._cache_obstacle_indices()

    def initialize_square_positions(self):
        shape = np.ones(np.uint16(np.ones(2) * self.ObstaclesSize / self.WorldScaling))
        number = np.uint16(
            self.ObstaclesDensity * self.DimensionsScaled[0] * self.DimensionsScaled[1] / np.sum(shape)
        )
        self.Obstacles[
            np.unravel_index(rng.integers(self.Obstacles.size, size=number), self.Obstacles.shape)
        ] = True
        self.Obstacles = ndimage.binary_dilation(self.Obstacles, shape)
        self.Obstacles = ndimage.binary_fill_holes(self.Obstacles).astype(bool)
        ndimage.distance_transform_edt(self.Obstacles, return_indices=True, indices=self.ObstaclesIndices)
        self._cache_obstacle_indices()

    def initialize_u_shape_positions(self):
        t = getattr(self, '_u_thickness', 3)
        shape = np.zeros(np.uint16(np.ones(2) * self.ObstaclesSize / self.WorldScaling), dtype=bool)
        shape[:, :t] = True
        shape[-t:, :] = True
        shape[:, -t:] = True
        if getattr(self, '_u_number_scaled', True):
            number = np.uint16(
                self.ObstaclesDensity * self.DimensionsScaled[0] * self.DimensionsScaled[1] / np.sum(shape)
            )
        else:
            number = np.uint16(
                self.ObstaclesDensity * self.Dimensions[0] * self.Dimensions[1] / self.ObstaclesSize ** 2
            )
        self.Obstacles[
            np.unravel_index(rng.integers(self.Obstacles.size, size=number), self.Obstacles.shape)
        ] = True
        self.Obstacles = ndimage.binary_dilation(self.Obstacles, shape)
        self.Obstacles = ndimage.binary_fill_holes(self.Obstacles)
        ndimage.distance_transform_edt(self.Obstacles, return_indices=True, indices=self.ObstaclesIndices)
        self._cache_obstacle_indices()

    def initialize_cross_shape_positions(self):
        shape = np.zeros(np.uint16(np.ones(2) * self.ObstaclesSize / self.WorldScaling), dtype=bool)
        lo = np.uint16(shape.shape[1] / 2 - 1.5)
        hi = np.uint16(shape.shape[1] / 2 + 1.5)
        shape[:, lo:hi] = True
        shape[lo:hi, :] = True
        number = np.uint16(
            self.ObstaclesDensity * self.DimensionsScaled[0] * self.DimensionsScaled[1] / np.sum(shape)
        )
        self.Obstacles[
            np.unravel_index(rng.integers(self.Obstacles.size, size=number), self.Obstacles.shape)
        ] = True
        self.Obstacles = ndimage.binary_dilation(self.Obstacles, shape)
        self.Obstacles = ndimage.binary_fill_holes(self.Obstacles)
        ndimage.distance_transform_edt(self.Obstacles, return_indices=True, indices=self.ObstaclesIndices)
        self._cache_obstacle_indices()


class BoxExponential(_BaseWorld):
    """Exponential gradients in a closed box"""

    def __init__(self, SampleNumber, SampleInterval):
        self.LigandNumber = 2
        self.LigandGradientLengthScale = np.array([4e2, 4e2])
        self.LigandBackgroundConcentration = np.array([1, 1])
        self._set_dimensions([1e4, 1e3, 1e3], 1)
        self.Records = WorldRecords(self, SampleNumber, SampleInterval, mode='static_x')
        self.GradientDirection = np.array([1, 1])
        self.GradientOffset = np.array([0, self.Dimensions[0]])
        self._inv_length_scale = 1.0 / self.LigandGradientLengthScale
        self._scaled_dir = self.GradientDirection / self.LigandGradientLengthScale
        self._scaled_offset = self.GradientOffset / self.LigandGradientLengthScale

    def update(self, CellBody, SimulationTimeStep):
        self.check_world_boundaries(CellBody)

    def record(self, Clock):
        self.Records.Time[self.Records.Iterator] = Clock
        if not self.Records._profile_recorded:
            x = np.arange(self.DimensionsScaled[0], dtype=np.float64)[:, None] * self.WorldScaling
            self.Records._LigandProfile[:] = self.LigandBackgroundConcentration[None, :] * np.exp(
                x * self._scaled_dir[None, :] + self._scaled_offset[None, :]
            )
            self.Records._profile_recorded = True
        self.Records.Iterator += 1

    def get_ligand_concentration(self, CellBody):
        x = CellBody.Position[:, 0, None]
        return self.LigandBackgroundConcentration[None, :] * np.exp(
            x * self._scaled_dir[None, :] + self._scaled_offset[None, :]
        )


class BoxHillEquation(_BaseWorld):
    """Sigmoidal gradients in a closed box"""

    def __init__(self, SampleNumber, SampleInterval):
        self.LigandNumber = 2
        self.LigandMaxConcentration = np.array([1e4, 1e4])
        self.LigandHalfGradient = np.array([5e3, 5e3])
        self.LigandGradientSlope = np.array([3, 3])
        self._set_dimensions([1e4, 1e3, 1e3], 1)
        self.Records = WorldRecords(self, SampleNumber, SampleInterval, mode='static_x')
        self.GradientDirection = np.array([1, -1])
        self.GradientOffset = np.array([0, self.Dimensions[0]])

    def update(self, CellBody, SimulationTimeStep):
        self.check_world_boundaries(CellBody)

    def record(self, Clock):
        self.Records.Time[self.Records.Iterator] = Clock
        if not self.Records._profile_recorded:
            x = (np.arange(self.DimensionsScaled[0], dtype=np.float64) + 0.5)[:, None] * self.WorldScaling
            denom = x * self.GradientDirection[None, :] + self.GradientOffset[None, :]
            self.Records._LigandProfile[:] = self.LigandMaxConcentration[None, :] / (
                1.0 + (self.LigandHalfGradient[None, :] / denom) ** self.LigandGradientSlope[None, :]
            )
            self.Records._profile_recorded = True
        self.Records.Iterator += 1

    def get_ligand_concentration(self, CellBody):
        denom = (0.01 + CellBody.Position[:, 0, None]) * self.GradientDirection[None, :] + self.GradientOffset[None, :]
        return self.LigandMaxConcentration[None, :] / (
            1.0 + (self.LigandHalfGradient[None, :] / denom) ** self.LigandGradientSlope[None, :]
        )


class BoxLinear(_BaseWorld):
    """Linear gradients in a closed box"""

    def __init__(self, SampleNumber, SampleInterval):
        self.GradientSlope = np.array([0.1, -0.1])
        self.LigandBackgroundConcentration = np.array([1, 1e3 + 1])
        self.LigandNumber = 2
        self._set_dimensions([10000, 1000, 100], 100)
        self.Records = WorldRecords(self, SampleNumber, SampleInterval, mode='static_x')

    def update(self, CellBody, SimulationTimeStep):
        self.check_world_boundaries(CellBody)

    def record(self, Clock):
        self.Records.Time[self.Records.Iterator] = Clock
        if not self.Records._profile_recorded:
            x = np.arange(self.DimensionsScaled[0], dtype=np.float64)[:, None] * self.WorldScaling
            self.Records._LigandProfile[:] = (
                self.LigandBackgroundConcentration[None, :] + x * self.GradientSlope[None, :]
            )
            self.Records._profile_recorded = True
        self.Records.Iterator += 1

    def get_ligand_concentration(self, CellBody):
        return self.LigandBackgroundConcentration[None, :] + CellBody.Position[:, 0, None] * self.GradientSlope[None, :]


class ThreadmillLinear(_BaseWorld):
    """Linear gradients in a closed box with bulk flow"""

    def __init__(self, SampleNumber, SampleInterval):
        self.GradientSlope = np.array([5e-3, 5e-3])
        self.LigandBackgroundConcentration = np.array([1e-6, 1e-6])
        self.LigandNumber = 2
        self._set_dimensions([50000, 5000, 5000], 10)
        self.Records = WorldRecords(self, SampleNumber, SampleInterval, mode='static_x')
        self.FlowRate = -20

    def update(self, CellBody, SimulationTimeStep):
        CellBody.Position[:, 0] += self.FlowRate * SimulationTimeStep
        self.check_world_boundaries(CellBody)

    def record(self, Clock):
        self.Records.Time[self.Records.Iterator] = Clock
        if not self.Records._profile_recorded:
            x = np.arange(self.DimensionsScaled[0], dtype=np.float64)[:, None] * self.WorldScaling
            self.Records._LigandProfile[:] = (
                self.LigandBackgroundConcentration[None, :] + x * self.GradientSlope[None, :]
            )
            self.Records._profile_recorded = True
        self.Records.Iterator += 1

    def get_ligand_concentration(self, CellBody):
        return self.LigandBackgroundConcentration[None, :] + CellBody.Position[:, 0, None] * self.GradientSlope[None, :]

    def initialize_cell_positions(self, CellBody):
        CellBody.Position[:, 0] = CellBody.Position[:, 0] * self._dims_float[0] * 0.95
        CellBody.Position[:, 1:] = CellBody.Position[:, 1:] * self._dims_float[1:] * rng.random((CellBody.CellNumber, 2))


class ThreadmillExponential(_BaseWorld):
    """Exponential gradients in a closed box with bulk flow"""

    def __init__(self, SampleNumber, SampleInterval):
        self.LigandNumber = 2
        self.LigandGradientLengthScale = np.array([1e3, 1e3])
        self.LigandBackgroundConcentration = np.array([1, 1])
        self._set_dimensions([1.5e4, 1.5e3, 1.5e3], 10)
        self.Records = WorldRecords(self, SampleNumber, SampleInterval, mode='static_x')
        self.FlowRate = -1
        self._inv_length_scale = 1.0 / self.LigandGradientLengthScale

    def update(self, CellBody, SimulationTimeStep):
        CellBody.Position[:, 0] += self.FlowRate * SimulationTimeStep
        self.check_world_boundaries(CellBody)

    def record(self, Clock):
        self.Records.Time[self.Records.Iterator] = Clock
        if not self.Records._profile_recorded:
            x = np.arange(self.DimensionsScaled[0], dtype=np.float64)[:, None] * self.WorldScaling
            self.Records._LigandProfile[:] = self.LigandBackgroundConcentration[None, :] * np.exp(
                x * self._inv_length_scale[None, :]
            )
            self.Records._profile_recorded = True
        self.Records.Iterator += 1

    def get_ligand_concentration(self, CellBody):
        return self.LigandBackgroundConcentration[None, :] * np.exp(
            CellBody.Position[:, 0, None] * self._inv_length_scale[None, :]
        )

    def initialize_cell_positions(self, CellBody):
        CellBody.Position[:, 0] = CellBody.Position[:, 0] * self._dims_float[0] * 0.5
        CellBody.Position[:, 1:] = CellBody.Position[:, 1:] * self._dims_float[1:] * rng.random((CellBody.CellNumber, 2))


class StepLigand(_BaseWorld):
    """Uniform chemical concentrations with sudden changes at specified times"""

    def __init__(self, SampleNumber, SampleInterval):
        self.LigandNumber = 2
        self._set_dimensions([5000, 5000, 50], 100)
        self._step_concentrations = (
            np.array([1.0, 1.0]),
            np.array([6.0, 1.0]),
            np.array([6.0, 4.0]),
            np.array([1.0, 4.0]),
        )
        self.LigandConcentration = self._step_concentrations[0]
        self.Time = 0.0
        self.Records = WorldRecords(self, SampleNumber, SampleInterval, mode='uniform_t')

    def update(self, CellBody, SimulationTimeStep):
        self.Time += SimulationTimeStep
        if self.Time > 70:
            self.LigandConcentration = self._step_concentrations[0]
        elif self.Time > 50:
            self.LigandConcentration = self._step_concentrations[3]
        elif self.Time > 30:
            self.LigandConcentration = self._step_concentrations[2]
        elif self.Time > 10:
            self.LigandConcentration = self._step_concentrations[1]
        self.check_world_boundaries(CellBody)

    def record(self, Clock):
        self.Records.Time[self.Records.Iterator] = Clock
        self.Records._LigandTimeSeries[0, 0, :, self.Records.Iterator] = self.LigandConcentration
        self.Records.Iterator += 1

    def get_ligand_concentration(self, CellBody):
        return np.broadcast_to(self.LigandConcentration, (CellBody.CellNumber, self.LigandNumber))


class Maze_and_Diffusion(_MazeMixin, _BaseWorld):
    """Reaction-diffusion gradients with physical obstacles"""

    def __init__(self, SampleNumber, SampleInterval):
        self._set_dimensions([5000, 500, 100], 10)
        self._init_obstacles(shape_type='u', u_thickness=3, u_number_scaled=True)

        self.LigandNumber = 2
        self.LigandSourceConcentration = np.array([1000, 0], dtype=np.float64)
        self.LigandInitialConcentration = np.array([1000, 1e-6], dtype=np.float64)
        self.LigandDiffusionCoefficient = np.array([5e2, 4e2], dtype=np.float64)
        self.LigandConcentration = (
            np.ones(np.append(self.DimensionsScaled, self.LigandNumber), dtype=np.float64)
            * self.LigandInitialConcentration[None, None, None, :]
        )
        self._inv_voxel_volume = 1.0 / (self.WorldScaling ** 3)
        self._diff_buf = np.empty(tuple(self.DimensionsScaled), dtype=np.float64)
        self._cached_dt = None
        self._cached_sigmas = None

        self.Records = WorldRecords(self, SampleNumber, SampleInterval, mode='full')

    def update(self, CellBody, SimulationTimeStep):
        self.check_world_boundaries(CellBody)
        self.update_consumption_diffusion(CellBody, SimulationTimeStep)

    def record(self, Clock):
        self.Records.Time[self.Records.Iterator] = Clock
        self.Records.LigandConcentration[:, :, :, self.Records.Iterator] = np.mean(
            self.LigandConcentration, axis=2
        )
        self.Records.Iterator += 1

    def get_ligand_concentration(self, CellBody):
        scaled = CellBody.PositionScaledWorld
        return self.LigandConcentration[scaled[:, 0], scaled[:, 1], scaled[:, 2], :]

    def check_world_boundaries(self, CellBody):
        super().check_world_boundaries(CellBody)
        self._resolve_obstacle_collisions(CellBody)

    def initialize_cell_positions(self, CellBody):
        super().initialize_cell_positions(CellBody)
        CellBody.PositionScaledWorld = np.uint16(CellBody.Position / self.WorldScaling)

    def update_consumption_diffusion(self, CellBody, SimulationTimeStep):
        if self._cached_dt != SimulationTimeStep:
            self._cached_dt = SimulationTimeStep
            self._cached_sigmas = np.sqrt(
                self.LigandDiffusionCoefficient / self.WorldScaling * SimulationTimeStep
            )

        scaled = CellBody.PositionScaledWorld
        idx = (scaled[:, 0], scaled[:, 1], scaled[:, 2])
        has_obs = self._obs_x.size > 0
        for k in range(self.LigandNumber):
            conc_k = self.LigandConcentration[:, :, :, k]
            np.subtract.at(conc_k, idx, CellBody.LigandConsumed[:, k] * self._inv_voxel_volume)
            np.clip(conc_k, 1e-12, None, out=conc_k)
            if self.LigandSourceConcentration[k] > 0:
                conc_k[-1, :, :] = self.LigandSourceConcentration[k]
            if has_obs:
                conc_k[self._obs_x, self._obs_y, :] = conc_k[self._obs_src_x, self._obs_src_y, :]
            np.copyto(self._diff_buf, conc_k)
            ndimage.gaussian_filter(self._diff_buf, sigma=self._cached_sigmas[k], output=self._diff_buf)
            conc_k[:] = self._diff_buf


class OpenCapillary(_BaseWorld):
    """Reaction-diffusion gradients with a constant source"""

    def __init__(self, SampleNumber, SampleInterval):
        self._set_dimensions([10000, 1000, 100], 25)
        self.LigandNumber = 2
        self.LigandSourceConcentration = np.array([1e3, 1e3], dtype=np.float64)
        self.LigandInitialConcentration = np.array([1e3, 1e3], dtype=np.float64)
        self.LigandDiffusionCoefficient = np.array([1e3, 1e3], dtype=np.float64)
        self.LigandConcentration = (
            np.ones(np.append(self.DimensionsScaled, self.LigandNumber), dtype=np.float64)
            * self.LigandInitialConcentration[None, None, None, :]
        )
        self._inv_voxel_volume = 1.0 / (self.WorldScaling ** 3)
        self._diff_buf = np.empty(tuple(self.DimensionsScaled), dtype=np.float64)
        self._cached_dt = None
        self._cached_sigmas = None
        self.Records = WorldRecords(self, SampleNumber, SampleInterval, mode='full')

    def update(self, CellBody, SimulationTimeStep):
        self.check_world_boundaries(CellBody)
        self.update_consumption_diffusion(CellBody, SimulationTimeStep)

    def record(self, Clock):
        self.Records.Time[self.Records.Iterator] = Clock
        self.Records.LigandConcentration[:, :, :, self.Records.Iterator] = np.mean(
            self.LigandConcentration, axis=2
        )
        self.Records.Iterator += 1

    def get_ligand_concentration(self, CellBody):
        scaled = CellBody.PositionScaledWorld
        return self.LigandConcentration[scaled[:, 0], scaled[:, 1], scaled[:, 2], :]

    def check_world_boundaries(self, CellBody):
        super().check_world_boundaries(CellBody)
        scaled = np.uint16(CellBody.Position / self.WorldScaling)
        np.minimum(scaled, self.DimensionsScaled - 1, out=scaled)
        CellBody.PositionScaledWorld = scaled

    def initialize_cell_positions(self, CellBody):
        super().initialize_cell_positions(CellBody)
        CellBody.PositionScaledWorld = np.uint16(CellBody.Position / self.WorldScaling)

    def update_consumption_diffusion(self, CellBody, SimulationTimeStep):
        if self._cached_dt != SimulationTimeStep:
            self._cached_dt = SimulationTimeStep
            self._cached_sigmas = np.sqrt(
                self.LigandDiffusionCoefficient / self.WorldScaling * SimulationTimeStep
            )

        scaled = CellBody.PositionScaledWorld
        idx = (scaled[:, 0], scaled[:, 1], scaled[:, 2])
        for k in range(self.LigandNumber):
            conc_k = self.LigandConcentration[:, :, :, k]
            np.subtract.at(conc_k, idx, CellBody.LigandConsumed[:, k] * self._inv_voxel_volume)
            np.clip(conc_k, 1e-12, None, out=conc_k)
            if self.LigandSourceConcentration[k] > 0:
                conc_k[-1, :, :] = self.LigandSourceConcentration[k]
            np.copyto(self._diff_buf, conc_k)
            ndimage.gaussian_filter(self._diff_buf, sigma=self._cached_sigmas[k], output=self._diff_buf)
            conc_k[:] = self._diff_buf


class Maze_and_Exponential(_MazeMixin, _BaseWorld):
    """Exponential gradients with physical obstacles"""

    def __init__(self, SampleNumber, SampleInterval):
        self._set_dimensions([1000, 1000, 100], 25)
        self._init_obstacles(shape_type='u', u_thickness=5, u_number_scaled=False)
        self.LigandNumber = 2
        self.LigandBackgroundConcentration = np.array([1e2, 1e2])
        self.LigandGradientLengthScale = np.array([3e3, 3e3])
        self._inv_length_scale = 1.0 / self.LigandGradientLengthScale
        self.Records = WorldRecords(self, SampleNumber, SampleInterval, mode='static_x')

    def update(self, CellBody, SimulationTimeStep):
        self.check_world_boundaries(CellBody)

    def record(self, Clock):
        self.Records.Time[self.Records.Iterator] = Clock
        if not self.Records._profile_recorded:
            x = np.arange(self.DimensionsScaled[0], dtype=np.float64)[:, None] * self.WorldScaling
            self.Records._LigandProfile[:] = self.LigandBackgroundConcentration[None, :] * np.exp(
                x * self._inv_length_scale[None, :]
            )
            self.Records._profile_recorded = True
        self.Records.Iterator += 1

    def get_ligand_concentration(self, CellBody):
        return self.LigandBackgroundConcentration[None, :] * np.exp(
            CellBody.Position[:, 0, None] * self._inv_length_scale[None, :]
        )

    def initialize_cell_positions(self, CellBody):
        super().initialize_cell_positions(CellBody)
        CellBody.PositionScaledWorld = np.uint16(CellBody.Position / self.WorldScaling)

    def check_world_boundaries(self, CellBody):
        super().check_world_boundaries(CellBody)
        self._resolve_obstacle_collisions(CellBody)
