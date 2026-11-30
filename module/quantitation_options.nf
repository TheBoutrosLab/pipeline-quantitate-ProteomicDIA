/** Read an optional parameter without triggering Nextflow's undefined-parameter warning. */
def optionalParameter(Map parameters, String name, Object fallback = null) {
    parameters.containsKey(name) ? parameters[name] : fallback
}

/** Quote one shell argument, including apostrophes. */
def quoteArgument(Object value) {
    "'" + value.toString().replace("'", "'\"'\"'") + "'"
}

/** Flatten arbitrary native subsections and reject duplicate parameter paths. */
def flattenOptions(Map options, String prefix = '') {
    def flattened = [:]
    options.each { key, value ->
        def name = (prefix ? "${prefix}:${key}" : key.toString()).toString()
        def entries = value instanceof Map ? flattenOptions(value, name) : [(name): value]
        entries.each { path, item ->
            if (flattened.containsKey(path)) {
                throw new IllegalArgumentException("Duplicate tool parameter path: ${path}")
            }
            flattened[path] = item
        }
    }
    flattened
}

/** Preserve native parameter names; booleans enable/disable presence flags. */
def toolOptions(Map options, String prefix) {
    flattenOptions(options).collect { key, value ->
        if (value instanceof Boolean) return value ? quoteArgument(prefix + key) : ''
        def values = value instanceof List ? value : [value]
        quoteArgument(prefix + key) + ' ' + values.collect { quoteArgument(it) }.join(' ')
    }.findAll { it }.join(' ')
}

/** Emit explicit positive/negative PyProphet switches, including false overrides. */
def pyprophetOptions(Map options) {
    def switches = flattenOptions(options).collectEntries { key, value ->
        // Profiling is a presence-only flag; the other Boolean options have --no-* forms.
        if (!(value instanceof Boolean) || key == 'profile') return [(key): value]
        def flag = value ? key : (key.startsWith('no-') ? key.substring(3) : 'no-' + key)
        [(flag): true]
    }
    toolOptions(switches, '--')
}
