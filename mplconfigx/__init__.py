#!/usr/bin/env python
# -*- coding: utf-8 -*-
import os
import socket
from sys import platform

import matplotlib.pyplot as plt

__version__ = "0.1"
__author__ = "Yaswant Pradhan"


def load():
    """Load custom configuration for matplotlib.

    - Automatically switch backend if needed
    - Set preferred fonts for sans-serif and monospace
    - Show grid lines
    - Set smaller marker size (5)
    - Set inward tick direction
    """
    # Switch backend to Agg if using a non-interactive environment
    if platform.startswith('linux'):
        if 'spice' in socket.gethostname() or os.getenv('DISPLAY') is None:
            plt.switch_backend('Agg')

    # Avoid backend conflict
    plt.rcParams["backend_fallback"] = True

    # Set custom fonts
    def_sans = plt.rcParamsDefault.get('font.sans-serif', [])
    def_mono = plt.rcParamsDefault.get('font.monospace', [])
    font = {
        'family': 'sans-serif',
        'sans-serif': ['Helvetica', 'Arial', 'Fira Sans', *def_sans],
        'monospace': ['Consolas', 'Courier New', 'Fira Mono', *def_mono],
    }
    plt.rc('axes', grid=True)
    plt.rc('font', **font)
    plt.rc('lines', markersize=5)
    plt.rc(('xtick', 'ytick'), direction='in')


def reset():
    """Reset/unload any custom matplotlib configuration."""
    plt.rcdefaults()
