import json
import os
import pickle
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import analysis
import cell_bodies
import cell_minds
import lineages
import parse_override_parameters
import run_simulation
import simulate
import worlds


class TestPyBacKinesis(unittest.TestCase):
    def test_equilibrium_resting_activity_and_methylation_reset(self):
        simulate.set_seed(123)
        mind = cell_minds.EcoliMind(25, 2, 10)
        body = cell_bodies.EcoliBody(25, 2, 10)
        world = worlds.StepLigand(2, 10)
        world.initialize_cell_positions(body)
        mind.update(body, world, 0.01)

        np.testing.assert_allclose(mind.ClusterTotalRelativeActivity, 0.37, atol=1e-6)
        self.assertFalse(mind.ResetReceptorMethylation.any())

    def test_chunk_loop_vs_step_loop_parity(self):
        if not simulate._HAS_NUMBA:
            self.skipTest("Numba not installed")
        for wcls in (worlds.BoxExponential, worlds.BoxHillEquation, worlds.BoxLinear, worlds.ThreadmillLinear, worlds.ThreadmillExponential):
            with self.subTest(world=wcls.__name__):
                simulate.set_seed(321)
                m1 = cell_minds.EcoliMind(8, 5, 10)
                b1 = cell_bodies.EcoliBody(8, 5, 10)
                l1 = lineages.NoEvolution(8, 5, 10)
                w1 = wcls(5, 10)
                r_chunk = simulate.start_simulation(m1, b1, w1, l1, 50, 0.01)

                orig_nb = simulate._HAS_NUMBA
                try:
                    simulate._HAS_NUMBA = False
                    simulate.set_seed(321)
                    m2 = cell_minds.EcoliMind(8, 5, 10)
                    b2 = cell_bodies.EcoliBody(8, 5, 10)
                    l2 = lineages.NoEvolution(8, 5, 10)
                    w2 = wcls(5, 10)
                    r_step = simulate.start_simulation(m2, b2, w2, l2, 50, 0.01)
                finally:
                    simulate._HAS_NUMBA = orig_nb

                np.testing.assert_allclose(r_chunk.CellBody.Position, r_step.CellBody.Position, rtol=1e-12, atol=1e-12)
                np.testing.assert_allclose(r_chunk.CellMind.Methylation, r_step.CellMind.Methylation, rtol=1e-12, atol=1e-12)
                np.testing.assert_allclose(r_chunk.CellBody.Records.Position, r_step.CellBody.Records.Position, rtol=1e-12, atol=1e-12)

    def test_box_hill_boundary_safety_near_upper_wall(self):
        world = worlds.BoxHillEquation(2, 1)
        body = cell_bodies.EcoliBody(3, 2, 1)
        body.Position[:, 0] = np.array([9999.99, 9999.999, 10000.0])
        conc = world.get_ligand_concentration(body)
        self.assertTrue(np.all(np.isfinite(conc)))
        self.assertTrue(np.all(conc > 0.0))

    def test_maze_obstacle_collision_clears_obstacles(self):
        simulate.set_seed(7)
        world = worlds.Maze_and_Diffusion(2, 1)
        body = cell_bodies.EcoliBody(200, 2, 1)
        world.initialize_cell_positions(body)
        world.check_world_boundaries(body)
        scaled = body.PositionScaledWorld
        self.assertFalse(np.any(world.Obstacles[scaled[:, 0], scaled[:, 1]]))

    def test_world_override_parameters(self):
        with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as tf:
            json.dump({"World": {"FlowRate": -5.0}}, tf)
            path = tf.name
        try:
            ov = parse_override_parameters.parse_json([path])
            world = worlds.ThreadmillExponential(2, 10, ov.World)
            self.assertEqual(world.FlowRate, -5.0)
        finally:
            os.remove(path)

    def test_deterministic_seeding(self):
        def run_once():
            simulate.set_seed(999)
            mind = cell_minds.EcoliMind(10, 5, 10)
            body = cell_bodies.EcoliBody(10, 5, 10)
            lin = lineages.NoEvolution(10, 5, 10)
            world = worlds.ThreadmillExponential(5, 10)
            return simulate.start_simulation(mind, body, world, lin, 50, 0.01)

        r1 = run_once()
        r2 = run_once()
        np.testing.assert_array_equal(r1.CellBody.Position, r2.CellBody.Position)
        np.testing.assert_array_equal(r1.CellMind.Methylation, r2.CellMind.Methylation)

    def test_numba_vs_numpy_parity_on_reaction_diffusion(self):
        if not worlds._HAS_NUMBA:
            self.skipTest("Numba not installed")
        simulate.set_seed(42)
        world_nb = worlds.Maze_and_Diffusion(2, 10)
        body_nb = cell_bodies.EcoliBody(15, 2, 10)
        world_nb.initialize_cell_positions(body_nb)
        body_nb.LigandConsumed[:] = 0.25

        world_np = worlds.Maze_and_Diffusion(2, 10)
        world_np.Obstacles[:] = world_nb.Obstacles
        world_np.ObstaclesIndices[:] = world_nb.ObstaclesIndices
        world_np._cache_obstacle_indices()
        world_np.LigandConcentration[:] = world_nb.LigandConcentration
        body_np = cell_bodies.EcoliBody(15, 2, 10)
        body_np.Position[:] = body_nb.Position
        body_np.PositionScaledWorld = body_nb.PositionScaledWorld.copy()
        body_np.LigandConsumed[:] = 0.25

        world_nb.update_consumption_diffusion(body_nb, 0.01)
        orig_flag = worlds._HAS_NUMBA
        try:
            worlds._HAS_NUMBA = False
            world_np.update_consumption_diffusion(body_np, 0.01)
        finally:
            worlds._HAS_NUMBA = orig_flag

        np.testing.assert_allclose(world_nb.LigandConcentration, world_np.LigandConcentration, rtol=1e-12, atol=1e-12)

    def test_simple_evolution_divides_cell_zero_and_inherits_state(self):
        simulate.set_seed(11)
        mind = cell_minds.EcoliMind(5, 2, 1)
        body = cell_bodies.EcoliBody(5, 2, 1)
        lin = lineages.SimpleEvolution(5, 2, 1)
        world = worlds.BoxLinear(2, 1)
        world.initialize_cell_positions(body)
        mind.update(body, world, 0.01)

        # Force only cell 0 to divide (previously skipped due to np.any([0]) == False)
        body.CellSize[:] = 1.0
        body.CellSize[0] = body.CellMaximunSize + 0.5
        body.CellPoleAge[:] = 0.0
        lin.update(body, mind, world)

        self.assertTrue(lin.HasMutated)
        self.assertEqual(body.CellSize[0], 1.0)
        victim = int(lin.DeathIndices[0])
        self.assertNotEqual(victim, 0)
        np.testing.assert_array_equal(body.Position[victim], body.Position[0])
        np.testing.assert_array_equal(mind.Methylation[victim], mind.Methylation[0])

    def test_all_worlds_continue_concatenate_and_record_size(self):
        world_classes = [
            worlds.BoxExponential,
            worlds.BoxHillEquation,
            worlds.BoxLinear,
            worlds.ThreadmillLinear,
            worlds.ThreadmillExponential,
            worlds.StepLigand,
            worlds.Maze_and_Diffusion,
            worlds.OpenCapillary,
            worlds.Maze_and_Exponential,
        ]
        for wcls in world_classes:
            with self.subTest(world=wcls.__name__):
                simulate.set_seed(5)
                mind = cell_minds.EcoliMind(6, 4, 10)
                body = cell_bodies.EcoliBody(6, 4, 10)
                lin = lineages.NoEvolution(6, 4, 10)
                world = wcls(4, 10)
                r1 = simulate.start_simulation(mind, body, world, lin, 40, 0.01)
                r2 = simulate.continue_simulation(r1, 40)
                cat = analysis.concatenate_results(r1, r2)
                self.assertEqual(cat.World.Records.LigandConcentration.shape[3], 8)
                self.assertTrue(np.all(cat.CellBody.Records.CellSize > 0))
                drift = analysis.calculate_mean_drift_velocity(cat)
                self.assertEqual(drift.shape, (3,))

    def test_toml_config_run_simulation_and_plot_results(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            cwd = os.getcwd()
            os.chdir(tmpdir)
            try:
                out_file = os.path.join(tmpdir, "test_out.p")
                toml_file = os.path.join(tmpdir, "sim.toml")
                with open(toml_file, "w") as tf:
                    tf.write(
                        f'[simulation]\n'
                        f'cells = 8\n'
                        f'time = 2.0\n'
                        f'dt = 0.01\n'
                        f'sample_dt = 0.5\n'
                        f'world = "BoxHillEquation"\n'
                        f'lineage = "SimpleEvolution"\n'
                        f'output = "{out_file}"\n'
                        f'seed = 77\n\n'
                        f'[CellMind]\n'
                        f'CheY = 5.0\n'
                    )
                run_simulation.main([toml_file])
                with open(out_file, "rb") as f:
                    res = pickle.load(f)
                self.assertEqual(res.CellBody.CellNumber, 8)
                self.assertEqual(res.World.__class__.__name__, "BoxHillEquation")
                self.assertEqual(res.Lineage.__class__.__name__, "SimpleEvolution")
                analysis.plot_results(res)
                self.assertTrue(os.path.exists("plot_MotorG.png"))
            finally:
                os.chdir(cwd)


if __name__ == "__main__":
    unittest.main()
