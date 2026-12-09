# Surakkha's water engine: rain falling on Kolkata, flowing through its lanes and collecting in its low ground.
#
# Shallow water in the local-inertial form (Bates, Horritt and Fewtrell 2010, J. Hydrology 387; the stability limit of
# de Almeida and Bates 2013), the scheme of the LISFLOOD-FP urban flood model, on a 20 m grid. Buildings are not
# cut out of the grid; each cell keeps its open share phi (integral porosity, Sanders, Schubert and Gallegos 2008):
# water is stored only in the open part of a cell and flows through the open part of each face. Rain on roofs runs
# into the open part of the same cell.
#
# Per step: faces get a new discharge from the water-surface slope with Manning friction; outflows are scaled so no
# cell gives more water than it holds (so depths stay >= 0 and mass is conserved exactly); then each cell gets its
# inflow minus outflow, its rain, and its losses: soaking-in on green land, the city's drains (an assumed rate,
# replaced once KMC's own figure is known) and canals and the Hooghly, which take whatever reaches them.
import numpy as np
from numba import njit, prange

G = 9.81


@njit(parallel=True, cache=True)
def _faces(z, h, phi, n, qx, qy, dt, dx):
    H, W = h.shape
    for i in prange(H):
        for j in range(1, W):
            el, er = z[i, j - 1] + h[i, j - 1], z[i, j] + h[i, j]
            hf = max(el, er) - max(z[i, j - 1], z[i, j])
            if hf <= 1e-4:
                qx[i, j] = 0.0
                continue
            nn = 0.5 * (n[i, j - 1] + n[i, j])
            q = qx[i, j]
            qx[i, j] = (q - G * hf * dt * (er - el) / dx) / (1.0 + G * dt * nn * nn * abs(q) / hf ** (7.0 / 3.0))
    for i in prange(1, H):
        for j in range(W):
            el, er = z[i - 1, j] + h[i - 1, j], z[i, j] + h[i, j]
            hf = max(el, er) - max(z[i - 1, j], z[i, j])
            if hf <= 1e-4:
                qy[i, j] = 0.0
                continue
            nn = 0.5 * (n[i - 1, j] + n[i, j])
            q = qy[i, j]
            qy[i, j] = (q - G * hf * dt * (er - el) / dx) / (1.0 + G * dt * nn * nn * abs(q) / hf ** (7.0 / 3.0))


@njit(parallel=True, cache=True)
def _limit(h, phi, qx, qy, dt, dx, scale):
    """Scale each cell's outflows so it cannot give more than it holds (volume per unit face width: q*psi*dx*dt)."""
    H, W = h.shape
    for i in prange(H):
        for j in range(W):
            out = 0.0
            if j > 0 and qx[i, j] < 0: out -= qx[i, j] * min(phi[i, j - 1], phi[i, j])
            if j < W - 1 and qx[i, j + 1] > 0: out += qx[i, j + 1] * min(phi[i, j], phi[i, j + 1])
            if i > 0 and qy[i, j] < 0: out -= qy[i, j] * min(phi[i - 1, j], phi[i, j])
            if i < H - 1 and qy[i + 1, j] > 0: out += qy[i + 1, j] * min(phi[i, j], phi[i + 1, j])
            have = h[i, j] * phi[i, j] * dx           # volume per unit length of face, m^2
            want = out * dt
            scale[i, j] = 1.0 if want <= have or want <= 0 else have / want
    for i in prange(H):
        for j in range(1, W):
            q = qx[i, j]
            qx[i, j] = q * (scale[i, j - 1] if q > 0 else scale[i, j])
    for i in prange(1, H):
        for j in range(W):
            q = qy[i, j]
            qy[i, j] = q * (scale[i - 1, j] if q > 0 else scale[i, j])


@njit(parallel=True, cache=True)
def _cells(h, phi, qx, qy, dt, dx, rain, soak, drain, chan, lost):
    """Continuity, rain and losses. lost[i, j] accumulates water removed (m^3), per cell."""
    H, W = h.shape
    for i in prange(H):
        for j in range(W):
            net = 0.0
            if j > 0: net += qx[i, j] * min(phi[i, j - 1], phi[i, j])
            if j < W - 1: net -= qx[i, j + 1] * min(phi[i, j], phi[i, j + 1])
            if i > 0: net += qy[i, j] * min(phi[i - 1, j], phi[i, j])
            if i < H - 1: net -= qy[i + 1, j] * min(phi[i, j], phi[i + 1, j])
            v = h[i, j] * phi[i, j] * dx * dx + net * dx * dt + rain[i, j] * dt * dx * dx
            if chan[i, j]:
                gone = v                                   # canals and the river take everything that reaches them
            else:
                gone = min(v, (soak[i, j] + drain) * dt * dx * dx)
            v -= gone
            lost[i, j] += gone
            h[i, j] = v / (phi[i, j] * dx * dx)


class Flood:
    def __init__(self, z, phi, n, soak, chan, dx=20.0, drain_mm_h=0.0, alpha=0.7, dt_max=10.0):
        self.z = z.astype(np.float64); self.phi = np.maximum(phi.astype(np.float64), 0.05)
        self.n = n.astype(np.float64); self.soak = soak.astype(np.float64); self.chan = chan.astype(np.bool_)
        self.dx, self.alpha, self.dt_max = dx, alpha, dt_max
        self.drain = drain_mm_h / 1000.0 / 3600.0
        H, W = z.shape
        self.h = np.zeros((H, W)); self.qx = np.zeros((H, W + 1)); self.qy = np.zeros((H + 1, W))
        self.scale = np.ones((H, W)); self.lost = np.zeros((H, W)); self.rained = 0.0
        self.hmax = np.zeros((H, W)); self.wet_s = np.zeros((H, W)); self.t = 0.0

    def volume(self):
        return float((self.h * self.phi).sum() * self.dx * self.dx)

    def step(self, rain_mm_h, until):
        """Advance to time `until` (s) with constant rain: one rate (mm/h) or a grid of rates, one per cell."""
        r = np.broadcast_to(np.asarray(rain_mm_h, dtype=np.float64) / 1000.0 / 3600.0, self.h.shape).copy()
        while self.t < until - 1e-9:
            hm = float(self.h.max())
            dt = min(self.dt_max, self.alpha * self.dx / np.sqrt(G * max(hm, 1e-3)), until - self.t)
            _faces(self.z, self.h, self.phi, self.n, self.qx, self.qy, dt, self.dx)
            _limit(self.h, self.phi, self.qx, self.qy, dt, self.dx, self.scale)
            _cells(self.h, self.phi, self.qx, self.qy, dt, self.dx, r, self.soak, self.drain, self.chan, self.lost)
            self.rained += float(r.sum()) * dt * self.dx * self.dx
            np.maximum(self.hmax, self.h, out=self.hmax)
            self.wet_s += dt * (self.h > 0.10)
            self.t += dt


def self_test():
    """Lake at rest over bumpy ground stays at rest; rain on a closed basin is all accounted for."""
    rng = np.random.default_rng(1)
    z = rng.uniform(0, 2, (60, 80)); phi = rng.uniform(0.3, 1.0, (60, 80))
    n = np.full_like(z, 0.035); zero = np.zeros_like(z); nochan = np.zeros(z.shape, bool)
    f = Flood(z, phi, n, zero, nochan)
    f.h = np.maximum(3.0 - z, 0.0)
    v0 = f.volume(); f.step(0.0, 600.0)
    rest = float(np.abs(f.h + z - 3.0).max()); vel = float(max(np.abs(f.qx).max(), np.abs(f.qy).max()))
    g = Flood(z, phi, n, np.full_like(z, 5e-7), nochan, drain_mm_h=2.0)
    g.step(50.0, 1800.0); g.step(0.0, 5400.0)
    balance = (g.volume() + g.lost.sum() - g.rained) / g.rained
    print(f'lake at rest: surface moved {rest:.2e} m, largest flow {vel:.2e} m2/s, volume change {f.volume() - v0:.2e} m3')
    print(f'rain on a closed basin: rained {g.rained:.1f} m3, standing {g.volume():.1f}, drained or soaked {g.lost.sum():.1f}; '
          f'unaccounted {balance:.2e} of the rain')
    assert rest < 1e-9 and vel < 1e-9 and abs(balance) < 1e-9
    print('self-test passed')


if __name__ == '__main__':
    self_test()
