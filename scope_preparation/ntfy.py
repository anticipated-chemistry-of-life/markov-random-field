"""Send messages to an ntfy server, in the JSON form that `acol` sends too."""

import contextlib
import http.client
import json
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

# The priority of a message that asks the reader to act.
HIGH_PRIORITY = 4
# ntfy.sh stores a scheduled message up to about a second after it accepts it. Until then, a
# cancellation or a replacement does not find the message. Both wait this long first.
SETTLE_SECONDS = 3


class _NoRedirect(urllib.request.HTTPRedirectHandler):
    """A redirected POST arrives as a GET without the message, so it counts as rejected."""

    def redirect_request(self, *arguments) -> None:
        return None


def replace(server: str, topic: str, sequence_id: str, **message) -> None:
    """Send `message`, with the fields of ntfy's JSON format, in place of the scheduled message
    with `sequence_id` on `topic`.

    A message that does not arrive is only a warning, so that it changes nothing else.
    """
    time.sleep(SETTLE_SECONDS)
    _send(
        f"the notification '{message['title']}' was not delivered to {server}",
        server,
        "",
        data=json.dumps(
            {"topic": topic, "sequence_id": sequence_id, **message}
        ).encode(),
        headers={"Content-Type": "application/json"},
    )


def cancel(server: str, topic: str, sequence_id: str) -> None:
    """Delete the scheduled message with `sequence_id` from `topic`.

    A cancellation that does not arrive is only a warning.
    """
    time.sleep(SETTLE_SECONDS)
    path = f"{urllib.parse.quote(topic, safe='')}/{urllib.parse.quote(sequence_id, safe='')}"
    _send(
        f"the scheduled notification '{sequence_id}' was not cancelled at {server}",
        server,
        path,
        method="DELETE",
    )


def _send(failed: str, server: str, path: str, **request) -> None:
    """Send one request, and print a warning that starts with `failed` if it does not succeed."""
    try:
        opener = urllib.request.build_opener(_NoRedirect)
        url = f"{server.rstrip('/')}/{path}"
        opener.open(urllib.request.Request(url, **request), timeout=10).close()
        return
    except urllib.error.HTTPError as error:
        failure = f"HTTP status {error.code}"
    except (OSError, ValueError, http.client.HTTPException) as error:
        failure = str(error)
    # A closed terminal takes no warning, and that must not end the launch.
    with contextlib.suppress(OSError):
        print(f"WARNING: {failed}: {failure}", file=sys.stderr, flush=True)
