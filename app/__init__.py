"""Flask app factory. No ORM and no frontend build step, so the project stays small."""

from __future__ import annotations

from flask import Flask

from . import config, db
from .sessions import get_or_create_session_id


def create_app() -> Flask:
    app = Flask(__name__)
    app.config["SECRET_KEY"] = config.SECRET_KEY
    app.config["MAX_CONTENT_LENGTH"] = config.MAX_CONTENT_LENGTH
    app.config["SESSION_COOKIE_HTTPONLY"] = True
    app.config["SESSION_COOKIE_SAMESITE"] = "Lax"
    app.config["SESSION_COOKIE_SECURE"] = not app.debug

    config.ensure_directories()
    db.init_db()

    from .routes.pages import pages_bp
    from .routes.api import api_bp

    app.register_blueprint(pages_bp)
    app.register_blueprint(api_bp, url_prefix="/api")

    @app.before_request
    def _ensure_session():
        get_or_create_session_id()

    return app
