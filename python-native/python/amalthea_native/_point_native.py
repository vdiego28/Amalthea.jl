"""Owned physical-spectrum batches using existing portable Rust kernels."""
import numpy as np
from . import _native


class _NativePoints:
    def __init__(self,model):
        grid=model.grid
        self.n,self.components=model.n,model.npol
        kerr=sum(response.kerr for response in model.responses)/(1. if grid.is_real else .75)
        kernels=[response.h for response in model.responses if response.h is not None]
        kernel=np.sum(kernels,axis=0).tolist() if kernels else None
        self.handle=_native.ModalPoints(len(grid.t),self.components,grid.is_real,
            grid.towin.tolist(),model.pre.tolist(),kerr,grid.to[1]-grid.to[0],kernel)

    def __call__(self,spectrum):
        supplied=np.asarray(spectrum)
        if supplied.ndim!=3 or supplied.shape[1:]!=(self.n,self.components):
            raise ValueError('native point spectra must have point/frequency/component axes')
        fields=np.array(supplied,dtype=complex,copy=True).transpose(0,2,1).ravel()
        result=self.handle.evaluate(fields,len(supplied))
        return np.asarray(result,dtype=complex).reshape(len(supplied),self.components,self.n).transpose(0,2,1).copy()


class _RadialProjection:
    """Bounded geometry reuse for fixed built-in modes only."""

    def __init__(self, handle, geometry):
        self.handle = handle
        self.geometry = geometry
        from .quadrature import _RadialGK21
        self.batches = {}
        self.pilot = _RadialGK21(geometry.lower[0], geometry.upper[0])

    def __call__(self, field, **quadrature):
        from .quadrature import integrate
        geometry = self.geometry
        field = np.asarray(field, dtype=complex)
        if field.ndim != 2 or field.shape[1] != len(geometry.space.modes) or not np.all(np.isfinite(field)):
            raise ValueError('modal field must be finite with shape (frequency, modes)')
        previous = None

        def batch(r):
            key = r.tobytes()
            if key not in self.batches:
                points = np.column_stack((r, np.zeros_like(r)))
                jacobian = np.where((r > geometry.lower[0]) & (r < geometry.upper[0]), 2*np.pi*r, 0.)
                if len(self.batches) >= 12:
                    self.batches.pop(next(iter(self.batches)))
                self.batches[key] = geometry.matrix(points), jacobian
            return self.batches[key]

        def accumulate(nodes, weights):
            sums = self.handle.project_radial(field, *batch(nodes[:, 0]), weights)
            return sums.view(np.float64).reshape(2, *field.shape, 2)

        def integrand(nodes):
            nonlocal previous
            # Nested rules may request the same leading nodes for their
            # estimate and error. Only reuse values for this field.
            prefix = 0
            radius = nodes[:, 0]
            if previous is not None:
                old, values = previous
                if len(old) < len(radius) and np.array_equal(old, radius[:len(old)]):
                    prefix = len(old)
            r = radius[prefix:]
            result = self.handle.project_radial(field, *batch(r)).reshape(len(r), *field.shape)
            if prefix:
                result = np.concatenate((values, result))
            previous = radius, result
            return result

        return integrate(integrand, geometry.lower[:1], geometry.upper[:1],
                         _pilot=self.pilot, _accumulate=accumulate, **quadrature)
