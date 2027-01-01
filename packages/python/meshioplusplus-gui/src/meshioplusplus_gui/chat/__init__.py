"""The assistant's chat engine, with no Qt.

:mod:`.transcript` holds a conversation and :mod:`.store` keeps it on disk,
:mod:`.providers` streams one model answer, :mod:`.tools` says what the model
may call, and :mod:`.loop` runs a question to its end: answer, tool calls
(asking first where they change or send something), results, next answer.
The panel is :mod:`..ui.assistant_dock`.
"""
