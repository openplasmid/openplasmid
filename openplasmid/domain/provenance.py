"""Stable references to preserved source bytes and operation outputs."""

from dataclasses import dataclass
from hashlib import sha256
from uuid import uuid4

from openplasmid.domain.coordinates import SelectionSegment
from openplasmid.domain.validation import isSha256Hex, isValidIdentity, isValidSpan


@dataclass(frozen=True, slots=True)
class IllustrationAttribution:
    """Source names supplied by a design illustration in GenBank record metadata."""

    illustration: str
    recordName: str
    backboneSource: str
    insertSource: str
    insertLabel: str

    @classmethod
    def fromAnnotations(cls, annotations: dict[str, object]) -> "IllustrationAttribution | None":
        """Read a complete, text-valued illustration block without resolving revision identities."""
        comments = annotations.get("structured_comment")
        block = (
            (comments.get("OpenPlasmid-Illustration") or comments.get("vibeGene-Illustration"))
            if isinstance(comments, dict)
            else None
        )
        if not isinstance(block, dict):
            return None
        values = []
        for field in ("Illustration", "Record name", "Backbone source", "Insert source", "Insert label"):
            value = block.get(field)
            if not isinstance(value, str) or not value.strip():
                return None
            values.append(value.strip())
        return cls(*values)


@dataclass(frozen=True, slots=True)
class DeclaredParent:
    """One user-reported use of an existing revision, with optional half-open intervals.

    The source and product intervals describe the same number of positions. The
    orientation, when reported, is relative to the product's stored axis.
    An absent orientation means the direction is unknown.
    """

    revisionId: str
    sourceSpan: SelectionSegment | None = None
    productSpan: SelectionSegment | None = None
    orientation: int | None = None

    def __post_init__(self) -> None:
        if not isValidIdentity(self.revisionId):
            raise ValueError("A reported parent requires a revision ID.")
        if self.orientation is not None and (
            type(self.orientation) is not int or self.orientation not in (-1, 1)
        ):
            raise ValueError("Reported orientation must be unknown, forward (+1), or reverse (-1).")
        if self.sourceSpan is None and self.productSpan is None:
            return
        for span in (self.sourceSpan, self.productSpan):
            if not isValidSpan(span):
                raise ValueError("Supply both source and product intervals with valid boundaries.")
        if self.sourceSpan[1] - self.sourceSpan[0] != self.productSpan[1] - self.productSpan[0]:
            raise ValueError("Reported source and product intervals must have the same length.")


@dataclass(frozen=True, slots=True)
class OutputReference:
    """Identify an immutable product by the generating operation and its local key."""

    operationId: str
    outputKey: str

    def __post_init__(self) -> None:
        if not isValidIdentity(self.operationId) or not isValidIdentity(self.outputKey):
            raise ValueError("A product reference requires a valid operation ID and output key.")


@dataclass(frozen=True, slots=True)
class SourceArtifact:
    """Describe the original bytes read during one intake.

    Attributes:
        artifactId: Opaque intake identity, independent of the byte checksum.
        filename: Original basename, without a machine-specific directory.
        sha256: SHA-256 of the exact bytes before decoding or parsing.
        byteCount: Number of original bytes read.
    """

    artifactId: str
    filename: str
    sha256: str
    byteCount: int

    @classmethod
    def fromCapture(cls, filename: str, capturedBytes: bytes) -> "SourceArtifact":
        """Give the import a new ID and record the size and SHA-256 digest of its source bytes."""
        return cls(str(uuid4()), filename, sha256(capturedBytes).hexdigest(), len(capturedBytes))

    def _validateIdentityAndFilename(
        self, *, identityMessage: str, filenameMessage: str,
    ) -> None:
        if not isValidIdentity(self.artifactId):
            raise ValueError(identityMessage)
        if (
            not isValidIdentity(self.filename)
            or "/" in self.filename
            or "\\" in self.filename
            or self.filename in (".", "..")
        ):
            raise ValueError(filenameMessage)

    def verifyCapture(self, capturedBytes: bytes) -> None:
        """Validate this occurrence and its exact bytes before storing or returning them."""
        self._validateIdentityAndFilename(
            identityMessage="A source artifact needs a nonblank identity.",
            filenameMessage="A source artifact needs a valid original filename.",
        )
        if (type(capturedBytes) is not bytes or type(self.byteCount) is not int
                or len(capturedBytes) != self.byteCount
                or sha256(capturedBytes).hexdigest() != self.sha256):
            raise ValueError(f"Captured bytes do not match artifact {self.artifactId} ({self.sha256}).")

    def validate(self) -> None:
        """Validate this artifact descriptor's identity, basename, SHA-256, and byte count."""
        if not isinstance(self, SourceArtifact):
            raise ValueError("Invalid artifact descriptor.")
        self._validateIdentityAndFilename(
            identityMessage="Invalid artifact descriptor.",
            filenameMessage="Invalid artifact descriptor.",
        )
        if (
            not isSha256Hex(self.sha256)
            or type(self.byteCount) is not int
            or self.byteCount <= 0
        ):
            raise ValueError("Invalid artifact descriptor.")
