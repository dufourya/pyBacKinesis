"""
This library defines the graphical window and different plots to animate the simulation.
"""

"""External libraries"""
import sys
import numpy as np
import pyqtgraph as pg


def _update_scatter(scatter, x, y):
    scatter.data['x'] = x
    scatter.data['y'] = y
    scatter.bounds[0] = None
    scatter.bounds[1] = None
    scatter.invalidate()


class MainWindow(pg.GraphicsLayoutWidget):

    def __init__(self, World, CellBody, CellMind, Lineage, SimulationTimeStep, FramePeriod):
        super(MainWindow, self).__init__(title='Chemotaxis')
        self.World = World
        self.CellBody = CellBody
        self.CellMind = CellMind
        self.Lineage = Lineage
        self.SimulationTimeStep = SimulationTimeStep
        self.FramePeriod = max(1, int(FramePeriod))
        lig_attr = getattr(self.World, 'LigandConcentration', None)
        self.has_ligand = lig_attr is not None and np.ndim(lig_attr) == 4
        self._has_uniform_ligand = lig_attr is not None and np.ndim(lig_attr) == 1
        self.has_obstacles = hasattr(self.World, 'Obstacles')
        self._has_evolution = hasattr(self.Lineage, 'evolve_population')
        self.clock = 0
        self._frame_count = 0
        self.ScreenGeometry = pg.Qt.QtWidgets.QApplication.primaryScreen().availableGeometry()
        self.resize(int(self.ScreenGeometry.width() * 0.75), int(self.ScreenGeometry.height() * 0.75))
        self.move(
            int((self.ScreenGeometry.width() / 2) - (self.frameSize().width() / 2)),
            int((self.ScreenGeometry.height() / 2) - (self.frameSize().height() / 2)),
        )
        self.initialize_simulation()
        self.initialize_plots()
        self.timer = pg.QtCore.QTimer()
        self.timer.timeout.connect(self.update_simulation)
        self.timer.start(0)

    def initialize_simulation(self):
        self.World.initialize_cell_positions(self.CellBody)
        self.World.record(0)
        self.CellBody.randomize_orientation()
        self.CellMind.update(self.CellBody, self.World, self.SimulationTimeStep)

    def _add_plot(self, *args, **kwargs):
        plot = self.ci.addPlot(*args, **kwargs)
        plot.setMouseEnabled(x=False, y=False)
        plot.hideButtons()
        return plot

    def initialize_plots(self):
        self.add_gradients()
        self.add_Cell_Position()
        self.add_CheY_MethylationRate()
        self.add_MethylationRate_MethylationRate()
        self.add_XPosition_Methylation()
        self.add_CheY_CheYp()
        # self.add_Age_LigandConsumedIntegrated()
        self.add_PoleAge_CellSize()

    def update_simulation(self):
        mind_update = self.CellMind.update
        body_update = self.CellBody.update
        world_update = self.World.update
        lineage_update = self.Lineage.update
        dt = self.SimulationTimeStep
        for _ in range(self.FramePeriod):
            mind_update(self.CellBody, self.World, dt)
            body_update(self.CellMind, dt)
            world_update(self.CellBody, dt)
            lineage_update(self.CellBody, self.CellMind, self.World)
        self.clock += self.FramePeriod
        self.update_plots()

    def update_plots(self):
        self._frame_count += 1
        pos_x = self.CellBody.Position[:, 0]
        pos_y = self.CellBody.Position[:, 1]
        _update_scatter(self.scatter_Cell_Position, pos_x, pos_y)
        if self._has_evolution and getattr(self.Lineage, 'HasMutated', True):
            log_meth_0 = np.log10(self.CellMind.ReceptorMethylationRate[:, 0])
            log_meth_1 = np.log10(self.CellMind.ReceptorMethylationRate[:, 1])
            _update_scatter(self.scatter_CheY_MethylationRate1, self.CellMind.CheY, log_meth_0)
            _update_scatter(self.scatter_CheY_MethylationRate2, self.CellMind.CheY, log_meth_1)
            _update_scatter(self.scatter_MethylationRate_MethylationRate, log_meth_0, log_meth_1)
            self.Lineage.HasMutated = False
        _update_scatter(self.scatter_XPosition_Methylation1, pos_x, self.CellMind.Methylation[:, 0])
        _update_scatter(self.scatter_XPosition_Methylation2, pos_x, self.CellMind.Methylation[:, 1])
        _update_scatter(self.scatter_CheY_CheYp, self.CellMind.CheY, self.CellMind.CheYp)
        # self.scatter_Age_LigandConsumedIntegrated1.setData(self.CellBody.CellPoleAge.max(axis=1),self.CellBody.LigandConsumedIntegrated[:,0])
        # self.scatter_Age_LigandConsumedIntegrated2.setData(self.CellBody.CellPoleAge.max(axis=1),self.CellBody.LigandConsumedIntegrated[:,1])
        pole_age_max = np.maximum(self.CellBody.CellPoleAge[:, 0], self.CellBody.CellPoleAge[:, 1])
        _update_scatter(self.scatter_PoleAge_CellSize, pole_age_max, self.CellBody.CellSize)
        if self._frame_count % 30 == 0:
            self.plot_PoleAge_CellSize.enableAutoRange(axis='xy', enable=False)
            self.plot_PoleAge_CellSize.autoRange()
        if self.has_ligand:
            conc = self.World.LigandConcentration
            auto_lvl = (self._frame_count % 10 == 1)
            self.image_gradient1.setImage(image=np.log(np.mean(conc[:, :, :, 0], axis=2)), autoLevels=auto_lvl)
            self.image_gradient2.setImage(image=np.log(np.mean(conc[:, :, :, 1], axis=2)), autoLevels=auto_lvl)
        elif self._has_uniform_ligand:
            conc = self.World.LigandConcentration
            shape = (int(self.World.DimensionsScaled[0]), int(self.World.DimensionsScaled[1]))
            self.image_gradient1.setImage(image=np.full(shape, np.log(conc[0])), autoLevels=True)
            self.image_gradient2.setImage(image=np.full(shape, np.log(conc[1])), autoLevels=True)

    def add_Cell_Position(self):
        self.plot_Cell_Position = self._add_plot(row=2, col=0, colspan=5, title='Cells')
        self.plot_Cell_Position.setRange(xRange=[0, self.World.Dimensions[0]], yRange=[0, self.World.Dimensions[1]])
        self.plot_Cell_Position.disableAutoRange()
        if self.has_obstacles:
            self.image_obstacles = pg.ImageItem(image=self.World.Obstacles, levels=(0, 5))
            self.image_obstacles.setRect(pg.QtCore.QRect(0, 0, int(self.World.Dimensions[0]), int(self.World.Dimensions[1])))
            self.plot_Cell_Position.addItem(self.image_obstacles)
        self.scatter_Cell_Position = pg.ScatterPlotItem(
            x=self.CellBody.Position[:, 0], y=self.CellBody.Position[:, 1], tip=None
        )
        self.scatter_Cell_Position.setSize(3)
        self.scatter_Cell_Position.setPen(None)
        self.scatter_Cell_Position.setBrush(100, 200, 150, 200)
        self.plot_Cell_Position.addItem(self.scatter_Cell_Position)
        self.plot_Cell_Position.setAspectLocked()
        self.plot_Cell_Position.hideAxis('left')
        self.plot_Cell_Position.hideAxis('bottom')

    def add_gradients(self):
        rec_conc = self.World.Records.LigandConcentration
        step = 1 if self.has_ligand else max(1, max(rec_conc.shape[0], rec_conc.shape[1]) // 1000)

        self.plot_gradient1 = self._add_plot(row=0, col=0, colspan=5, title='Gradient 1')
        self.plot_gradient1.hideAxis('left')
        self.plot_gradient1.hideAxis('bottom')
        self.image_gradient1 = pg.ImageItem(image=np.log(rec_conc[::step, ::step, 0, 0]), autoLevels=True)
        self.plot_gradient1.addItem(self.image_gradient1)
        self.plot_gradient1.setAspectLocked()
        self.plot_gradient1.disableAutoRange()

        self.plot_gradient2 = self._add_plot(row=1, col=0, colspan=5, title='Gradient 2')
        self.plot_gradient2.hideAxis('left')
        self.plot_gradient2.hideAxis('bottom')
        self.image_gradient2 = pg.ImageItem(image=np.log(rec_conc[::step, ::step, 1, 0]), autoLevels=True)
        self.plot_gradient2.addItem(self.image_gradient2)
        self.plot_gradient2.setAspectLocked()
        self.plot_gradient2.disableAutoRange()

    def add_CheY_MethylationRate(self):
        self.plot_CheY_MethylationRate = self._add_plot(row=3, col=0, colspan=1, rowspan=1)
        self.plot_CheY_MethylationRate.setLabel('bottom', text='CheY', units='uM')
        self.plot_CheY_MethylationRate.setLabel('left', text='Methylation rate', units='1/s')
        self.scatter_CheY_MethylationRate1 = pg.ScatterPlotItem(
            x=self.CellMind.CheY, y=np.log10(self.CellMind.ReceptorMethylationRate[:, 0]), tip=None
        )
        self.scatter_CheY_MethylationRate1.setSize(3)
        self.scatter_CheY_MethylationRate1.setPen(None)
        self.scatter_CheY_MethylationRate1.setBrush(255, 102, 0, 200)
        self.scatter_CheY_MethylationRate2 = pg.ScatterPlotItem(
            x=self.CellMind.CheY, y=np.log10(self.CellMind.ReceptorMethylationRate[:, 1]), tip=None
        )
        self.scatter_CheY_MethylationRate2.setSize(3)
        self.scatter_CheY_MethylationRate2.setPen(None)
        self.scatter_CheY_MethylationRate2.setBrush(0, 98, 255, 200)
        self.plot_CheY_MethylationRate.addItem(self.scatter_CheY_MethylationRate1)
        self.plot_CheY_MethylationRate.addItem(self.scatter_CheY_MethylationRate2)
        if not self._has_evolution:
            self.plot_CheY_MethylationRate.autoRange()
            self.plot_CheY_MethylationRate.disableAutoRange()

    def add_MethylationRate_MethylationRate(self):
        self.plot_MethylationRate_MethylationRate = self._add_plot(row=3, col=1, colspan=1, rowspan=1)
        self.plot_MethylationRate_MethylationRate.setLabel('bottom', text='Methylation rate 1', units='1/s')
        self.plot_MethylationRate_MethylationRate.setLabel('left', text='Methylation rate 2', units='1/s')
        self.scatter_MethylationRate_MethylationRate = pg.ScatterPlotItem(
            x=np.log10(self.CellMind.ReceptorMethylationRate[:, 0]),
            y=np.log10(self.CellMind.ReceptorMethylationRate[:, 1]),
            tip=None,
        )
        self.scatter_MethylationRate_MethylationRate.setSize(3)
        self.scatter_MethylationRate_MethylationRate.setPen(None)
        self.scatter_MethylationRate_MethylationRate.setBrush(200, 100, 100, 200)
        self.plot_MethylationRate_MethylationRate.addItem(self.scatter_MethylationRate_MethylationRate)
        if not self._has_evolution:
            self.plot_MethylationRate_MethylationRate.autoRange()
            self.plot_MethylationRate_MethylationRate.disableAutoRange()

    def add_XPosition_Methylation(self):
        self.plot_XPosition_Methylation = self._add_plot(row=3, col=2, colspan=1, rowspan=1)
        self.plot_XPosition_Methylation.setLabel('bottom', text='X Position', units='um')
        self.plot_XPosition_Methylation.setLabel('left', text='Receptor Methylation', units='#')
        self.plot_XPosition_Methylation.setRange(
            xRange=[0, self.World.Dimensions[0]],
            yRange=[self.CellMind.ReceptorMethylationMin, self.CellMind.ReceptorMethylationMax],
        )
        self.plot_XPosition_Methylation.disableAutoRange()
        self.scatter_XPosition_Methylation1 = pg.ScatterPlotItem(
            x=self.CellBody.Position[:, 0], y=self.CellMind.Methylation[:, 0], tip=None
        )
        self.scatter_XPosition_Methylation1.setSize(3)
        self.scatter_XPosition_Methylation1.setPen(None)
        self.scatter_XPosition_Methylation1.setBrush(255, 102, 0, 200)
        self.scatter_XPosition_Methylation2 = pg.ScatterPlotItem(
            x=self.CellBody.Position[:, 0], y=self.CellMind.Methylation[:, 1], tip=None
        )
        self.scatter_XPosition_Methylation2.setSize(3)
        self.scatter_XPosition_Methylation2.setPen(None)
        self.scatter_XPosition_Methylation2.setBrush(0, 98, 255, 200)
        self.plot_XPosition_Methylation.addItem(self.scatter_XPosition_Methylation1)
        self.plot_XPosition_Methylation.addItem(self.scatter_XPosition_Methylation2)

    def add_CheY_CheYp(self):
        self.plot_CheY_CheYp = self._add_plot(row=3, col=3, colspan=1, rowspan=1)
        self.plot_CheY_CheYp.setLabel('bottom', text='CheY', units='uM')
        self.plot_CheY_CheYp.setLabel('left', text='CheYp', units='uM')
        if not self._has_evolution:
            chey_min = float(np.min(self.CellMind.CheY))
            chey_max = float(np.max(self.CellMind.CheY))
            pad = max(0.1, 0.05 * (chey_max - chey_min))
            self.plot_CheY_CheYp.setRange(xRange=[chey_min - pad, chey_max + pad], yRange=[0.0, chey_max + pad])
            self.plot_CheY_CheYp.disableAutoRange()
        self.scatter_CheY_CheYp = pg.ScatterPlotItem(x=self.CellMind.CheY, y=self.CellMind.CheYp, tip=None)
        self.scatter_CheY_CheYp.setSize(3)
        self.scatter_CheY_CheYp.setPen(None)
        self.scatter_CheY_CheYp.setBrush(200, 100, 100, 200)
        self.plot_CheY_CheYp.addItem(self.scatter_CheY_CheYp)

    def add_Age_LigandConsumedIntegrated(self):
        self.plot_Age_LigandConsumedIntegrated = self._add_plot(row=3, col=4, colspan=1, rowspan=1)
        self.plot_Age_LigandConsumedIntegrated.setLabel('bottom', text='Age', units='s')
        self.plot_Age_LigandConsumedIntegrated.setLabel('left', text='Ligand consumed', units='mol')
        self.scatter_Age_LigandConsumedIntegrated1 = pg.ScatterPlotItem(
            x=self.CellBody.CellPoleAge.max(axis=1), y=self.CellBody.LigandConsumedIntegrated[:, 0], tip=None
        )
        self.scatter_Age_LigandConsumedIntegrated1.setSize(3)
        self.scatter_Age_LigandConsumedIntegrated1.setPen(None)
        self.scatter_Age_LigandConsumedIntegrated1.setBrush(255, 102, 0, 200)
        self.scatter_Age_LigandConsumedIntegrated2 = pg.ScatterPlotItem(
            x=self.CellBody.CellPoleAge.max(axis=1), y=self.CellBody.LigandConsumedIntegrated[:, 1], tip=None
        )
        self.scatter_Age_LigandConsumedIntegrated2.setSize(3)
        self.scatter_Age_LigandConsumedIntegrated2.setPen(None)
        self.scatter_Age_LigandConsumedIntegrated2.setBrush(0, 98, 255, 200)
        self.plot_Age_LigandConsumedIntegrated.addItem(self.scatter_Age_LigandConsumedIntegrated1)
        self.plot_Age_LigandConsumedIntegrated.addItem(self.scatter_Age_LigandConsumedIntegrated2)

    def add_PoleAge_CellSize(self):
        self.plot_PoleAge_CellSize = self._add_plot(row=3, col=4, colspan=1, rowspan=1)
        self.plot_PoleAge_CellSize.setLabel('bottom', text='Pole Age', units='s')
        self.plot_PoleAge_CellSize.setLabel('left', text='Cell Size', units='um3')
        self.scatter_PoleAge_CellSize = pg.ScatterPlotItem(
            x=self.CellBody.CellPoleAge.max(axis=1), y=self.CellBody.CellSize, tip=None
        )
        self.scatter_PoleAge_CellSize.setSize(3)
        self.scatter_PoleAge_CellSize.setPen(None)
        self.scatter_PoleAge_CellSize.setBrush(200, 100, 100, 200)
        self.plot_PoleAge_CellSize.addItem(self.scatter_PoleAge_CellSize)
        self.plot_PoleAge_CellSize.autoRange()
        self.plot_PoleAge_CellSize.disableAutoRange()


def start_animation(CellMind, CellBody, World, Lineage, SimulationTimeStep, FramePeriod):
    """Create plots and start simulation"""
    App = pg.Qt.QtWidgets.QApplication(sys.argv)
    Main = MainWindow(World, CellBody, CellMind, Lineage, SimulationTimeStep, FramePeriod)
    Main.show()
    sys.exit(App.exec_())
