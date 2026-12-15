"""
This library contains various functions to analyze the results of simulations
"""

"""External libary"""
import copy
import numpy as np
import matplotlib.pyplot as plt


def _save_and_close(fig, filename):
    fig.savefig(filename, dpi=300, bbox_inches='tight')
    plt.close(fig)


def plot_results(Results):

    plt.style.use('fast')
    mind_rec = Results.CellMind.Records
    body_rec = Results.CellBody.Records
    mind_t = mind_rec.Time
    body_t = body_rec.Time

    fig, ax = plt.subplots()
    for kk in range(Results.CellMind.ReceptorNumber):
        ax.plot(mind_t, mind_rec.LigandConcentration[::10, kk, :].T, alpha=0.5, linewidth=0.5)
    ax.set_xlim([0, mind_t[-1]])
    ax.set_yscale('log')
    ax.axis('on')
    _save_and_close(fig, 'plot_LigandConcentration.png')

    for attr, filename in (
        ('MethylationAdapted', 'plot_MethylationAdapted.png'),
        ('MethylationState', 'plot_MethylationState.png'),
        ('ClusterRelativeActivity', 'plot_ClusterRelativeActivity.png'),
    ):
        fig, ax = plt.subplots()
        data = getattr(mind_rec, attr)
        for kk in range(Results.CellMind.ReceptorNumber):
            ax.plot(mind_t, data[::10, kk, :].T, alpha=0.5, linewidth=0.5)
        ax.axis('on')
        _save_and_close(fig, filename)

    fig, ax = plt.subplots()
    ax.plot(mind_t, mind_rec.ClusterTotalRelativeActivity[::10, :].T, alpha=0.5, linewidth=0.5)
    ax.axis('on')
    _save_and_close(fig, 'plot_ClusterTotalActivity.png')

    fig, ax = plt.subplots()
    ax.plot(body_t, body_rec.MotorG[::10, :].T, alpha=0.5, linewidth=0.5)
    ax.axis('on')
    _save_and_close(fig, 'plot_MotorG.png')

    fig, ax = plt.subplots()
    ax.plot(body_rec.Position[:, 0, :].T, body_rec.Position[:, 1, :].T, alpha=0.5, linewidth=0.5)
    ax.set_aspect(1.0)
    ax.set_xlim([0, Results.World.Dimensions[0]])
    ax.set_ylim([0, Results.World.Dimensions[1]])
    ax.axis('off')
    _save_and_close(fig, 'plot_CellTrajectory.png')

    fig, ax = plt.subplots()
    ax.scatter(body_rec.Position[:, 0, -1], body_rec.Position[:, 1, -1], s=2, alpha=0.5)
    t_idx = 1 if body_rec.Position.shape[2] > 1 else 0
    ax.scatter(body_rec.Position[:, 0, t_idx], body_rec.Position[:, 1, t_idx], s=1, alpha=0.5)
    ax.set_aspect(1.0)
    ax.set_xlim([0, Results.World.Dimensions[0]])
    ax.set_ylim([0, Results.World.Dimensions[1]])
    ax.axis('off')
    _save_and_close(fig, 'plot_FinalCellPosition.png')

    if hasattr(Results.World.Records, 'LigandConcentration'):
        fig = plt.figure()
        ax = fig.add_subplot(121)
        ax.imshow(np.log(Results.World.Records.LigandConcentration[:, :, 0, -1].T), origin='lower')
        ax.axis('off')
        ax = fig.add_subplot(122)
        ax.imshow(np.log(Results.World.Records.LigandConcentration[:, :, 1, -1].T), origin='lower')
        ax.axis('off')
        _save_and_close(fig, 'plot_WorldLigandConcentration.png')

    if hasattr(Results.World, 'Obstacles'):
        fig, ax = plt.subplots()
        ax.imshow(Results.World.Obstacles[:, :].T, origin='lower')
        ax.axis('off')
        _save_and_close(fig, 'plot_WorldObstacles.png')

    fig, ax = plt.subplots()
    bins_chey = np.linspace(0, 20, 40)
    ax.hist(mind_rec.CheY[:, 0], bins_chey, histtype='step')
    ax.hist(mind_rec.CheY[:, -1], bins_chey, histtype='step')
    _save_and_close(fig, 'plot_Distribution_CheY.png')

    fig, ax = plt.subplots()
    bins_meth = np.linspace(0, 1, 40)
    ax.hist(mind_rec.ReceptorMethylationRate[:, :, 0].ravel(), bins_meth, histtype='step')
    ax.hist(mind_rec.ReceptorMethylationRate[:, :, -1].ravel(), bins_meth, histtype='step')
    _save_and_close(fig, 'plot_Distribution_ReceptorMethylationRate.png')

    fig, ax = plt.subplots()
    ax.scatter(mind_rec.CheY[:, 0], mind_rec.ReceptorMethylationRate[:, 0, 0])
    ax.scatter(mind_rec.CheY[:, -1], mind_rec.ReceptorMethylationRate[:, 0, -1])
    _save_and_close(fig, 'plot_Scatter_CheY_ReceptorMethylationRate.png')


def _concatenate_record_arrays(records_list):
    template = copy.copy(records_list[-1])
    for key, val in template.__dict__.items():
        if key == '_LigandProfile':
            continue
        if isinstance(val, np.ndarray):
            arrays = [getattr(rec, key) for rec in records_list]
            setattr(template, key, np.concatenate(arrays, axis=val.ndim - 1))
    return template


def concatenate_results(*ResultsList):
    CatResults = copy.copy(ResultsList[-1])
    CatResults.CellMind = copy.copy(ResultsList[-1].CellMind)
    CatResults.CellBody = copy.copy(ResultsList[-1].CellBody)
    CatResults.World = copy.copy(ResultsList[-1].World)
    CatResults.Lineage = copy.copy(ResultsList[-1].Lineage)

    CatResults.CellMind.Records = _concatenate_record_arrays([r.CellMind.Records for r in ResultsList])
    CatResults.CellBody.Records = _concatenate_record_arrays([r.CellBody.Records for r in ResultsList])
    CatResults.World.Records = _concatenate_record_arrays([r.World.Records for r in ResultsList])
    CatResults.Lineage.Records = _concatenate_record_arrays([r.Lineage.Records for r in ResultsList])
    CatResults.StepNumber = sum(r.StepNumber for r in ResultsList)
    CatResults.Clock = sum(r.Clock for r in ResultsList)
    return CatResults


def calculate_mean_drift_velocity(Results):
    time = Results.CellBody.Records.Time
    elapsed = float(time[-1] - time[0]) if time.size > 1 else 0.0
    if elapsed <= 0.0:
        elapsed = Results.Clock
    return np.mean((Results.CellBody.Records.Position[:, :, -1] - Results.CellBody.Records.Position[:, :, 0]) / elapsed, axis=0)
