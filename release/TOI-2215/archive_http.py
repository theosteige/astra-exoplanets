"""Common session for optional archive checks. Never retry mismatched science data."""
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry


def archive_session():
    session = requests.Session()
    backoff = Retry(total=3, backoff_factor=1.5, allowed_methods=["GET"],
                    status_forcelist=[429, 500, 502, 503, 504])
    session.mount("https://", HTTPAdapter(max_retries=backoff))
    return session
