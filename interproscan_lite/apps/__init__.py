from ..datadir import normalize
from .base import Application
from .ncbifam import NCBIfam


APPLICATIONS: dict[str, type[Application]] = {
    normalize(app.name): app for app in (NCBIfam,)
}
