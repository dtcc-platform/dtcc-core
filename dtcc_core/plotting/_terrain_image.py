"""Project a georeferenced bitmap through a Matplotlib 3D view."""

import numpy as np
from matplotlib.backends.backend_agg import RendererAgg
from matplotlib.collections import PolyCollection
from matplotlib.image import BboxImage
from matplotlib.transforms import IdentityTransform
from scipy.ndimage import map_coordinates


class _TerrainImage(BboxImage):
    """Render a bitmap on a terrain mesh with perspective-correct sampling."""

    def __init__(self, ax, vertices, faces, bitmap, texels):
        super().__init__(ax.bbox, interpolation="nearest", zorder=0)
        self.set_data(bitmap)
        self.vertices = vertices
        self.faces = faces
        self.texels = texels

    def make_image(self, renderer, magnification=1.0, unsampled=False):
        bbox = self.bbox
        width, height = np.maximum(1, np.ceil(bbox.size * magnification)).astype(int)
        matrix = self.axes.get_proj()
        clip = self.vertices @ matrix[:, :3].T + matrix[:, 3]
        reciprocal_w = 1 / clip[:, 3]
        projected = clip[:, :3] * reciprocal_w[:, None]
        screen = self.axes.transData.transform(projected[:, :2])
        screen = (screen - bbox.p0) * magnification

        depth = projected[:, 2][self.faces].mean(axis=1)
        image = self._project_bitmap(screen, reciprocal_w, depth, width, height)
        return image[::-1].copy(), bbox.xmin, bbox.ymin, IdentityTransform()

    def _project_bitmap(self, screen, reciprocal_w, depth, width, height):
        triangles = screen[self.faces]
        face_ids = _visible_faces(triangles, depth, width, height, self.get_figure())
        rows, cols = np.nonzero(face_ids)
        faces = face_ids[rows, cols] - 1
        pixels = np.column_stack((cols + 0.5, height - rows - 0.5))
        weights = _barycentric(triangles[faces], pixels)

        # A screen-space weight must be divided by the vertex's clip-space w.
        vertices = self.faces[faces]
        weights *= reciprocal_w[vertices]
        weights /= weights.sum(axis=1, keepdims=True)
        samples = np.einsum("ni,nij->jn", weights, self.texels[vertices])
        bitmap = self.get_array()
        rgba = np.zeros((height, width, 4), dtype=np.uint8)
        for channel in range(3):
            rgba[rows, cols, channel] = map_coordinates(
                bitmap[:, :, channel], samples, order=1, mode="nearest"
            )
        rgba[rows, cols, 3] = 255
        return rgba


def _visible_faces(triangles, depth, width, height, figure):
    """Rasterize terrain face IDs in projected depth order."""
    area = _cross_2d(
        triangles[:, 1] - triangles[:, 0], triangles[:, 2] - triangles[:, 0]
    )
    visible = np.flatnonzero(np.abs(area) > 1e-10)
    order = visible[np.argsort(depth[visible])[::-1]]
    ids = order + 1
    rgb = ((ids[:, None] >> [0, 8, 16]) & 255) / 255
    target = RendererAgg(width, height, dpi=72)
    collection = PolyCollection(
        triangles[order],
        facecolors=rgb,
        edgecolors="none",
        antialiaseds=False,
        snap=False,
        transform=IdentityTransform(),
    )
    collection.set_figure(figure)
    collection.draw(target)
    rgba = np.asarray(target.buffer_rgba()).astype(np.int32)
    face_ids = rgba[:, :, 0] + (rgba[:, :, 1] << 8) + (rgba[:, :, 2] << 16)
    face_ids[rgba[:, :, 3] == 0] = 0
    return face_ids


def _barycentric(triangles, pixels):
    u = triangles[:, 1] - triangles[:, 0]
    v = triangles[:, 2] - triangles[:, 0]
    p = pixels - triangles[:, 0]
    area = _cross_2d(u, v)
    b = _cross_2d(p, v) / area
    c = _cross_2d(u, p) / area
    return np.column_stack((1 - b - c, b, c))


def _cross_2d(a, b):
    return a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]
