"""Send messages to an ntfy server, in the JSON form that `acol` sends too."""

import http.client
import json
import sys
import urllib.error
import urllib.request

# The priority of a message that asks the reader to act.
HIGH_PRIORITY = 4


class _NoRedirect(urllib.request.HTTPRedirectHandler):
    """A redirected POST arrives as a GET without the message, so it counts as rejected."""

    def redirect_request(self, *arguments) -> None:
        return None


def publish(server: str, topic: str, **message) -> None:
    """Send `message`, with the fields of ntfy's JSON format, to `topic`.

    A message that does not arrive is only a warning, so that it changes nothing else.
    """
    try:
        request = urllib.request.Request(
            server.rstrip("/") + "/",
            data=json.dumps({"topic": topic, **message}).encode(),
            headers={"Content-Type": "application/json"},
        )
        urllib.request.build_opener(_NoRedirect).open(request, timeout=10).close()
        return
    except urllib.error.HTTPError as error:
        failure = f"HTTP status {error.code}"
    except (OSError, ValueError, http.client.HTTPException) as error:
        failure = str(error)
    print(
        f"WARNING: the notification '{message['title']}' was not delivered to {server}: "
        f"{failure}",
        file=sys.stderr,
    )
