"""Console entry point for the chempkg package."""

from . import main as package_main


def run() -> None:
    """Invoke the package-level main helper."""
    package_main()


if __name__ == "__main__":  # pragma: no cover - manual invocation only
    run()
