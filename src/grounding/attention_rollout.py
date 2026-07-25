"""ViT attention rollout heatmaps for histopathology tiles."""

from __future__ import annotations

import math
from typing import Any

import numpy as np

try:
    import torch
    import torch.nn as nn

    _HAS_TORCH = True
except ImportError:
    _HAS_TORCH = False


def is_vit_backbone(backbone: str) -> bool:
    """Check if a backbone name suggests a ViT architecture.

    Parameters
    ----------
    backbone : str
        Backbone identifier string (e.g. ``"dinov2_vitb14"``).

    Returns
    -------
    bool
        True if the name contains a ViT indicator.
    """
    vit_indicators = ["vit", "deit", "dinov2", "beit", "mae"]
    backbone_lower = backbone.lower()
    return any(ind in backbone_lower for ind in vit_indicators)


def compute_attention_rollout(
    model: Any,
    img_tensor: Any,
    backbone: str = "dinov2_vitb14",
) -> np.ndarray | None:
    """Compute attention rollout from a Vision Transformer.

    Registers temporary forward hooks on every attention module to capture
    the raw QKV projections. For each layer the softmax attention is computed
    from Q and K, averaged over heads, mixed with the identity via
    ``0.5 * attn + 0.5 * I`` (residual connection), and row-normalised.
    The per-layer matrices are then multiplied in order to obtain the full
    rollout. Finally the CLS-token row is extracted, reshaped to the spatial
    patch grid, and min-max normalised.

    Parameters
    ----------
    model : torch.nn.Module
        A ViT-family model in eval mode.
    img_tensor : torch.Tensor
        Input image tensor, shape ``(1, C, H, W)``.
    backbone : str
        Backbone identifier; used only for the ViT check.

    Returns
    -------
    np.ndarray or None
        Normalised heatmap of shape ``(H_patches, W_patches)`` with values
        in [0, 1], or ``None`` if rollout cannot be computed (non-ViT
        backbone or torch unavailable).
    """
    if not _HAS_TORCH:
        return None

    if not is_vit_backbone(backbone):
        return None

    # Storage for captured attention weights per layer
    attention_maps: list[np.ndarray] = []
    hooks: list[Any] = []

    def _hook_fn(module: Any, input: Any, output: Any) -> None:
        """Forward hook that captures attention from a QKV linear layer."""
        # output shape: (B, N, 3 * num_heads * head_dim)
        B, N, C = output.shape
        num_heads = getattr(module, "_num_heads_rollout", None)
        if num_heads is None:
            # Infer: C must be 3 * num_heads * head_dim
            # Try common head dims
            for hd in [64, 48, 80, 96, 128, 32]:
                if C % (3 * hd) == 0:
                    num_heads = C // (3 * hd)
                    break
            if num_heads is None:
                return

        head_dim = C // (3 * num_heads)
        qkv = output.reshape(B, N, 3, num_heads, head_dim)
        q = qkv[:, :, 0]  # (B, N, num_heads, head_dim)
        k = qkv[:, :, 1]

        # (B, num_heads, N, head_dim)
        q = q.permute(0, 2, 1, 3)
        k = k.permute(0, 2, 1, 3)

        scale = math.sqrt(head_dim)
        attn = torch.matmul(q, k.transpose(-2, -1)) / scale  # (B, H, N, N)
        attn = torch.softmax(attn, dim=-1)

        # Average over heads -> (B, N, N)
        attn_avg = attn.mean(dim=1)
        attention_maps.append(attn_avg.detach().cpu().numpy()[0])

    # Register hooks on all qkv projection layers
    for name, module in model.named_modules():
        # Common patterns: attn.qkv (DINOv2/timm), attention.qkv
        if isinstance(module, nn.Linear) and "qkv" in name:
            # Try to infer num_heads from the parent attention module
            parent_name = ".".join(name.split(".")[:-1])
            parent = model
            for part in parent_name.split("."):
                if part:
                    parent = getattr(parent, part, parent)
            num_heads = getattr(parent, "num_heads", None)
            if num_heads is not None:
                module._num_heads_rollout = num_heads  # type: ignore[attr-defined]
            hooks.append(module.register_forward_hook(_hook_fn))

    if not hooks:
        return None

    # Forward pass
    try:
        with torch.no_grad():
            model(img_tensor)
    finally:
        for h in hooks:
            h.remove()
        # Clean up injected attributes
        for _name, module in model.named_modules():
            if hasattr(module, "_num_heads_rollout"):
                del module._num_heads_rollout

    if not attention_maps:
        return None

    # Rollout: multiply layer attention matrices with residual mixing
    N = attention_maps[0].shape[0]
    rollout = np.eye(N)

    for attn in attention_maps:
        # Residual connection: 0.5 * attention + 0.5 * identity
        mixed = 0.5 * attn + 0.5 * np.eye(N)
        # Row-normalise so each row sums to 1
        row_sums = mixed.sum(axis=-1, keepdims=True)
        row_sums = np.where(row_sums == 0, 1.0, row_sums)
        mixed = mixed / row_sums
        rollout = rollout @ mixed

    # CLS token (index 0) attention to patch tokens (index 1:)
    cls_attention = rollout[0, 1:]  # (num_patches,)

    # Reshape to spatial grid
    num_patches = len(cls_attention)
    grid_size = int(math.sqrt(num_patches))
    if grid_size * grid_size != num_patches:
        # Non-square patch grid; find closest factors
        for g in range(grid_size, 0, -1):
            if num_patches % g == 0:
                grid_h = g
                grid_w = num_patches // g
                break
        else:
            grid_h = grid_size
            grid_w = grid_size
    else:
        grid_h = grid_w = grid_size

    heatmap = cls_attention[: grid_h * grid_w].reshape(grid_h, grid_w)

    # Min-max normalisation
    h_min, h_max = heatmap.min(), heatmap.max()
    if h_max - h_min > 0:
        heatmap = (heatmap - h_min) / (h_max - h_min)
    else:
        heatmap = np.zeros_like(heatmap)

    return heatmap
