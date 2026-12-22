import axios from 'axios'
import Choices from 'choices.js'
import * as FilePond from 'filepond'
import { saveAs } from 'file-saver/FileSaver'
import { uniq, zip } from 'lodash'
import csv from 'papaparse'
import pako from 'pako'

import examples from '../examples/examples.json'

document.addEventListener('DOMContentLoaded', () => {
  // DOM elements
  const summaryTab = document.getElementById('summary-tab')
  const resultLink = document.getElementById('link-results')
  const submitButton = document.getElementById('btn-submit')
  const inputFile = document.getElementById('inputFile')
  const chartsContainer = document.getElementById('charts-container')
  const resultContainer = document.getElementById('result-container')
  const resultInfo = document.getElementById('result-info')
  const resultError = document.getElementById('result-error')
  const selectSample = Select(document.getElementById('select-sample'))
  const selectReadGroup = Select(document.getElementById('select-rg'))
  const selectExamples = Select(document.getElementById('select-examples'))
  const selectToc = Select(document.getElementById('select-toc'))

  // Ensure result-container is hidden on page load
  if (resultContainer) hideElement(resultContainer)
  if (resultError) hideElement(resultError)
  if (resultInfo) hideElement(resultInfo)
  if (summaryTab) summaryTab.innerHTML = ''

  $('[data-toggle="tooltip"]').tooltip()

  submitButton.addEventListener('click', function() {
    resultLink.click()
    run()
  })

  let data, exampleData, readGroups, summary

  const fileUpload = FilePond.create(inputFile)

  selectExamples.setChoices(
    examples.map(ex => ({
      value: ex.filename,
      label: ex.title
    })),
    'value',
    'label',
    true
  )

  function run() {
    const fileObjects = fileUpload.getFiles()

    if (fileObjects.length === 0) {
      showError('Error: no files specified')
      return
    }

    hideElement(resultContainer)
    hideElement(resultError)
    showElement(resultInfo)
    summaryTab.innerHTML = ''

    mergeInputs(fileObjects).then(() => {
      if (data) {
        try {
          handleSuccess(data)
        } catch (error) {
          console.error(error)
          showError(`Error: cannot display the data (${error.message}).`)
        }
      }
    })
  }

  function Select(element, options = {}) {
    if (!element) return { setChoices: () => {}, getValue: () => {} }
    return new Choices(
      element,
      Object.assign(
        {
          shouldSort: false,
          searchResultLimit: 50,
          searchFields: ['label']
        },
        options
      )
    )
  }

  function setSelectValues(select, values, labels = values) {
    select.values = values
    select.setChoices(
      values.map((v, i) => ({
        value: String(i),
        label: escapeHtml(labels[i]),
        selected: i === 0
      })),
      'value',
      'label',
      true
    )
  }

  function getSelectValue(select) {
    return (select.values || [])[select.getValue(true)]
  }

  function readFile(file) {
    const fileReader = new FileReader()

    return new Promise((resolve, reject) => {
      fileReader.onload = event => {
        const bytes = new Uint8Array(event.target.result)
        const isGzip =
          bytes.length > 1 && bytes[0] === 0x1f && bytes[1] === 0x8b
        let content
        try {
          content = isGzip
            ? pako.ungzip(bytes, { to: 'string' })
            : new TextDecoder().decode(bytes)
        } catch (error) {
          reject(`Error(${file.name}): corrupt gzip file.`)
          return
        }
        let fileData
        try {
          fileData = JSON.parse(content)
        } catch (error) {
          reject(`Error(${file.name}): not a JSON file.`)
          return
        }
        if (!fileData || !Array.isArray(fileData.samples)) {
          reject(`Error(${file.name}): wrong format, missing 'samples' key.`)
          return
        }
        resolve(fileData)
      }
      fileReader.onerror = () => {
        reject(`Error(${file.name}): cannot read file.`)
      }
      fileReader.readAsArrayBuffer(file)
    })
  }

  function mergeInputs(fileObjects) {
    const fileReads = []
    for (const fileObject of fileObjects) {
      fileReads.push(readFile(fileObject.file))
    }
    return Promise.all(fileReads)
      .then(fileData => {
        uniqueIds(fileData, fileObjects.map(f => f.filename))
        data = {
          samples: fileData
            .map(d => d.samples)
            .reduce((acc, cur) => acc.concat(cur))
        }
        consolidateSummaries(data)
      })
      .catch(error => {
        data = undefined
        showError(error)
      })
  }

  // unique ids
  function uniqueIds(fileData, fileNames) {
    const seen = new Set()
    const key = (sample, rg) => JSON.stringify([sample, rg])
    fileData.forEach((d, i) => {
      for (const sample of d.samples) {
        const rgIds = new Set()
        for (const rg of sample.readGroups) {
          const rgId = rg.id
          for (let n = 2; rgIds.has(rg.id); n += 1) {
            rg.id = `${rgId} #${n}`
          }
          rgIds.add(rg.id)
        }
        const sampleId = sample.id
        const isDuplicate = () =>
          [...rgIds].some(rg => seen.has(key(sample.id, rg)))
        for (let n = 1; isDuplicate(); n += 1) {
          sample.id = `${sampleId} (${fileNames[i]}${n > 1 ? ` #${n}` : ''})`
        }
        for (const rg of rgIds) {
          seen.add(key(sample.id, rg))
        }
      }
    })
  }

  function consolidateSummaries(data) {
    const allColumns = uniq(
      data.samples
        .map(s => s.summary.data.columns)
        .reduce((acc, cur) => acc.concat(cur))
    )
    for (const sample of data.samples) {
      const oldColumns = sample.summary.data.columns
      const oldRows = sample.summary.data.rows.map(
        row => new Map(zip(oldColumns, row))
      )
      sample.summary.data.columns = allColumns
      sample.summary.data.rows = []
      for (const row of oldRows) {
        sample.summary.data.rows.push(
          allColumns.map(col => (row.has(col) ? row.get(col) : null))
        )
      }
    }
  }

  function handleSuccess(data) {
    chartsContainer.innerHTML = ''

    const samples = uniq(data.samples.map(sample => sample.id))

    readGroups = {}
    data.samples.forEach(sample => {
      if (!(sample.id in readGroups)) {
        readGroups[sample.id] = new Set()
      }
      for (const rg of sample.readGroups) {
        readGroups[sample.id].add(rg.id)
      }
    })

    setSelectValues(selectSample, samples)
    setSelectValues(selectReadGroup, [...readGroups[samples[0]].values()])

    summary = {
      title: data.samples[0].summary.title,
      data: {
        columns: data.samples[0].summary.data.columns,
        rows: data.samples
          .map(s => s.summary.data.rows)
          .reduce((acc, cur) => acc.concat(cur))
      }
    }

    summaryTable(summary, true)
    populateToc(samples[0], [...readGroups[samples[0]].values()][0])
    vis(data, samples[0], [...readGroups[samples[0]].values()][0])
  }

  window.handleExampleSelectChange = handleExampleSelectChange
  function handleExampleSelectChange() {
    const example = selectExamples.getValue(true)
    showExample(example)
  }

  window.handleReadGroupSelectChange = handleReadGroupSelectChange
  function handleReadGroupSelectChange() {
    const sample = getSelectValue(selectSample)
    const readGroup = getSelectValue(selectReadGroup)
    chartsContainer.innerHTML = ''
    populateToc(sample, readGroup)
    showElement(resultInfo)
    setTimeout(() => {
      vis(data, sample, readGroup)
    })
  }

  window.handleSampleSelectChange = handleSampleSelectChange
  function handleSampleSelectChange() {
    const sample = getSelectValue(selectSample)
    const rgs = [...readGroups[sample].values()]
    setSelectValues(selectReadGroup, rgs)
    const readGroup = rgs[0]
    chartsContainer.innerHTML = ''
    populateToc(sample, readGroup)
    showElement(resultInfo)
    setTimeout(() => {
      vis(data, sample, readGroup)
    })
  }

  function populateToc(sample, readGroup) {
    const dataRg = data.samples
      .filter(s => s.id === sample)
      .find(s => s.readGroups.find(rg => rg.id === readGroup))
      .readGroups.find(rg => rg.id === readGroup)

    setSelectValues(
      selectToc,
      dataRg.metrics.map(metric => metric.id),
      dataRg.metrics.map(metric => metric.title)
    )
  }

  window.handleTocChange = handleTocChange
  function handleTocChange() {
    const targetId = getSelectValue(selectToc)
    setTimeout(() => {
      const el = document.getElementById(targetId)
      if (el) el.scrollIntoView()
    }, 0)
  }

  const chartDispatch = {
    bar: chart,
    line: chart,
    table: table
  }

  function vis(data, sample, readGroup) {
    hideElement(resultInfo)
    hideElement(resultError)
    showElement(resultContainer)

    const dataRg = data.samples
      .filter(s => s.id === sample)
      .find(s => s.readGroups.find(rg => rg.id === readGroup))
      .readGroups.find(rg => rg.id === readGroup)

    for (const metric of dataRg.metrics) {
      if (!Object.prototype.hasOwnProperty.call(chartDispatch, metric.type)) {
        console.warn(`Skipping metric of unknown type '${metric.type}'`)
        continue
      }
      chartDispatch[metric.type](metric, chartsContainer)
    }
  }

  function chart(metricData, parent) {
    const container = document.createElement('div')
    container.id = metricData.id
    parent.appendChild(container)

    const chartData = []
    for (let i = 0; i < metricData.y.data.length; i += 1) {
      const xData =
        metricData.x.data.length === metricData.y.data.length
          ? metricData.x.data[i].values
          : metricData.x.data[0].values
      const trace = {
        x: xData.map(x => (typeof x === 'string' ? escapeHtml(x) : x)),
        y: metricData.y.data[i].values,
        name: escapeHtml(metricData.y.data[i].title || '')
      }
      if (metricData.type === 'bar') {
        trace.type = 'bar'
      }
      chartData.push(trace)
    }

    let title = escapeHtml(metricData.title)
    if (metricData.subtitle) {
      title += `<br>${escapeHtml(metricData.subtitle)}`
    }

    const layout = {
      title,
      xaxis: {
        title: escapeHtml(metricData.x.axis.title),
        zeroline: false
      },
      yaxis: {
        title: escapeHtml(metricData.y.axis.title),
        zeroline: false
      }
    }

    if (metricData.type === 'bar' && metricData.y.data.length > 1) {
      layout.barmode = 'group'
      if (metricData.options && metricData.options.layout) {
        layout.barmode = metricData.options.layout
      }
    }

    if (metricData.x.axis.range) {
      layout.xaxis.range = metricData.x.axis.range
      if (!metricData.y.axis.range) {
        let yAxisRange = [0, 0]
        for (let i = 0; i < metricData.y.data.length; i += 1) {
          const yData = metricData.y.data[i].values
          const xData =
            metricData.x.data.length === metricData.y.data.length
              ? metricData.x.data[i].values
              : metricData.x.data[0].values
          for (const [x, y] of zip(xData, yData)) {
            if (
              x < metricData.x.axis.range[0] ||
              x > metricData.x.axis.range[1]
            ) {
              continue
            }
            if (y < yAxisRange[0]) {
              yAxisRange[0] = y
            }
            if (y > yAxisRange[1]) {
              yAxisRange[1] = y
            }
          }
        }
        if (yAxisRange[0] !== yAxisRange[1]) {
          layout.yaxis.range = yAxisRange
        }
      }
    }

    if (metricData.y.axis.range) {
      layout.yaxis.range = metricData.y.axis.range
    }

    Plotly.newPlot(container, chartData, layout)
  }

  function table(tableData, parent) {
    const html = `
      <h4>${escapeHtml(tableData.title)}</h4>
      <div style="overflow-x: auto;">
        <table class="table table-sm table-striped table-hover">
          <thead>
            <tr>
              ${tableData.data.columns
                .map(title => `<th scope="col">${escapeHtml(title)}</th>`)
                .join('')}
            </tr>
          </thead>
          <tbody>
            ${tableData.data.rows
              .map(
                row => `<tr>
                ${row
                  .map(
                    (value, i) =>
                      `<td title="${escapeHtml(
                        tableData.data.columns[i]
                      )}">${escapeHtml(value)}</td>`
                  )
                  .join('')}
              </tr>`
              )
              .join('')}
          </tbody>
        </table>
      </div>
    `
    const element = document.createElement('div')
    element.id = tableData.id
    element.innerHTML = html
    parent.appendChild(element)
  }

  function summaryTable(tableData, transpose = false) {
    let html = `
      <h4>${escapeHtml(tableData.title)}</h4>
      <div class="mb-2">
        <button type="button" class="btn btn-outline-primary" onclick="transpose()">
          <i class="fas fa-redo-alt" style="margin-right: 5px;"></i>
          Transpose table
        </button>
        <button type="button" class="btn btn-outline-primary" onclick="summaryDownload()">
          <i class="fas fa-file-download" style="margin-right: 5px;"></i>
          Download .csv
        </button>
      </div>
      <div style="overflow-x: auto;">
      `
    if (transpose) {
      const rows = zip(tableData.data.columns, ...tableData.data.rows)
      html += `
        <table id="summary-table" class="table table-sm table-striped table-hover" data-transposed>
          <tbody>
          ${rows
            .map(
              row => `<tr>
              ${row
                .map((value, i) => {
                  if (i === 0) {
                    return `<th scope="row">${escapeHtml(value)}</th>`
                  }
                  return `<td title="${escapeHtml(row[0])}">${
                    value === null ? '—' : escapeHtml(value)
                  }</td>`
                })
                .join('')}
            </tr>`
            )
            .join('')}
          </tbody>
        </table>
      `
    } else {
      html += `
        <table id="summary-table" class="table table-sm table-striped table-hover">
          <thead>
            <tr>
              ${tableData.data.columns
                .map(title => `<th scope="col">${escapeHtml(title)}</th>`)
                .join('')}
            </tr>
          </thead>
          <tbody>
            ${tableData.data.rows
              .map(
                row => `<tr>
                ${row
                  .map(
                    (value, i) =>
                      `<td title="${escapeHtml(tableData.data.columns[i])}">${
                        value === null ? '—' : escapeHtml(value)
                      }</td>`
                  )
                  .join('')}
              </tr>`
              )
              .join('')}
          </tbody>
        </table>
      `
    }
    html += '</div>'
    summaryTab.innerHTML = html
  }

  window.transpose = transpose
  function transpose() {
    const tableElement = document.querySelector('#summary-table')
    const isTransposed = tableElement && 'transposed' in tableElement.dataset
    summaryTable(summary, !isTransposed)
  }

  window.summaryDownload = summaryDownload
  function summaryDownload() {
    const tableElement = document.querySelector('#summary-table')
    const isTransposed = tableElement && 'transposed' in tableElement.dataset
    let dataArr
    if (isTransposed) {
      dataArr = zip(summary.data.columns, ...summary.data.rows)
    } else {
      dataArr = [summary.data.columns, ...summary.data.rows]
    }
    const csvData = csv.unparse(dataArr)
    const blob = new Blob([csvData], { type: 'text/plain;charset=utf-8' })
    saveAs(blob, 'alfred-summary-stats.csv')
  }

  function showExample(filename) {
    hideElement(resultContainer)
    hideElement(resultError)
    chartsContainer.innerHTML = ''
    summaryTab.innerHTML = ''
    showElement(resultInfo)
    resultLink.click()

    const url = `./examples/${filename}`
    axios
      .get(url, {
        responseType: 'arraybuffer'
      })
      .then(response => {
        const content = pako.ungzip(response.data, { to: 'string' })
        exampleData = JSON.parse(content)
        data = exampleData
        handleSuccess(data)
      })
      .catch(error => {
        console.error(error)
        showError(
          `Error: cannot load example '${filename}' (${error.message}).`
        )
      })
  }

  function showError(message) {
    hideElement(resultContainer)
    hideElement(resultInfo)
    summaryTab.innerHTML = ''

    showElement(resultError)
    const errorMsg = document.querySelector('#error-message')
    if (errorMsg) errorMsg.textContent = message
  }

  function escapeHtml(value) {
    return String(value)
      .replace(/&/g, '&amp;')
      .replace(/</g, '&lt;')
      .replace(/>/g, '&gt;')
      .replace(/"/g, '&#34;')
      .replace(/'/g, '&#39;')
  }

  function showElement(element) {
    if (element) element.classList.remove('d-none')
  }

  function hideElement(element) {
    if (element) element.classList.add('d-none')
  }
})
